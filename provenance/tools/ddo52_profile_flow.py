"""Noise-weighted line-profile injection with continuity-constrained m=3 refits."""
from math import erfc, sqrt

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares, minimize

from ddo52_field_pair import RINGS, load_fields, project, streams, tracer
from ddo52_octant_spectra import emitting_pixels


def flow_basis(r,phi,inc):
    # For the smooth tracer, F=R Sigma u_R and v_phi,3=i F'/(3 Sigma).
    # Values and derivatives vanish at the centre and the outer emission edge.
    nodes = np.array([0.,36.,72.,108.,RINGS[-1]])
    sigma = tracer(nodes,8.,77.,1.2)[0]
    eye = np.eye(6)
    flux = np.zeros((5,6))
    slope = np.zeros_like(flux)
    flux[1:4] = (nodes*sigma)[1:4,None]*eye[:3]
    slope[1:4] = 3*sigma[1:4,None]*eye[3:]
    spline = CubicHermiteSpline(nodes,flux,slope,extrapolate=False)
    gas = tracer(r,8.,77.,1.2)[0][:,None]
    u = spline(r)/(np.where(r>0,r,1.)[:,None]*gas)
    v = 1j*spline(r,1)/(3*gas)
    los = np.sin(inc)*np.exp(3j*phi[:,None])*(np.sin(phi[:,None])*u+np.cos(phi[:,None])*v)
    return np.column_stack((los.real,-los.imag))


def channel_model(weights,flux,los,basis,velocity,widths,centres,halfwidth,spatial,spectral,align):
    """Return exact channel flux and Jacobian with respect to the 12 flux parameters."""
    a,c = np.nonzero(abs(velocity[None,:]-centres[:,None])<=halfwidth)
    if len(np.unique(a))!=len(centres):
        raise ValueError("Empty channel selection")
    cov = spatial[np.ix_(a,a)]*spectral[np.ix_(c,c)]
    chol = np.linalg.cholesky(cov)
    blocks = []
    for j,centre in enumerate(centres):
        k = c[a==j]
        row = weights.getrow(j)
        ix = row.indices
        mass = row.data*flux[ix]
        if mass.sum()<=0:
            raise ValueError("Empty beam")
        design = np.column_stack((los[ix],basis[ix]))
        if align:
            # Remove the full intrinsic centroid, including the fitted flow contribution.
            design -= mass@design/mass.sum()
            design[:,0] += centre
        sigma = np.hypot(8.,.424*widths[k])
        blocks.append((design,velocity[k],sigma,mass))
    def evaluate(x):
        signal,jac = [],[]
        for design,v,s,m in blocks:
            offset = v[:,None]-(design[:,0]+design[:,1:]@x)
            line = np.exp(-.5*(offset/s[:,None])**2)*m/(np.sqrt(2*np.pi)*s[:,None])
            signal.append(line.sum(axis=1))
            jac.append((line*offset/s[:,None]**2)@design[:,1:])
        return np.concatenate(signal),np.vstack(jac)

    # For each aperture, all channels share the same projected velocity basis.
    # |Gaussian''| <= 1/(sqrt(2*pi)*sigma**3) for all line centres.
    gram = []
    for design, _, s, m in blocks:
        b = design[:, 1:]
        gram.append((b.T@(abs(m)[:, None]*b), 1/(np.sqrt(2*np.pi)*s**3)))

    def curvature(weights):
        matrix = np.zeros((12, 12))
        start = 0
        for moment, factor in gram:
            stop = start+len(factor)
            matrix += (abs(weights[start:stop])@factor)*moment
            start = stop
        if start != len(weights):
            raise ValueError("Mismatched projected channels")
        return max(0., float(np.linalg.eigvalsh(matrix)[-1]))

    evaluate.curvature = curvature
    return evaluate,chol,a,c


def refit(model,chol,data):
    zero = np.zeros(12)
    def whiten(x):
        return solve_triangular(chol,x,lower=True)
    cached_x = cached = None
    def evaluate(x):
        nonlocal cached_x,cached
        if not np.array_equal(x,cached_x):
            signal,jac = model(x)
            cached_x,cached = x.copy(),(whiten(signal-data),whiten(jac))
        return cached
    initial = np.linalg.norm(evaluate(zero)[0])
    fit = least_squares(lambda x:evaluate(x)[0],zero,jac=lambda x:evaluate(x)[1],
                        max_nfev=50,ftol=1e-8,xtol=1e-8)
    return dict(converged=bool(fit.success),evaluations=fit.nfev,
                initial_norm=float(initial),residual_norm=float(np.linalg.norm(fit.fun)),
                flux_parameters_kms=fit.x.tolist(),rank=int(np.linalg.matrix_rank(fit.jac)),
                knot_rms_kms=float(np.linalg.norm(fit.x)/np.sqrt(6)))


def projected_floor(models, chol, point, direction, radius):
    """Global lower bound from one projection of the whitened difference."""
    norm = np.linalg.norm(direction)
    if norm == 0:
        return 0.
    weights = solve_triangular(chol, direction/norm, lower=True, trans="T")
    lower = 0.
    for model, x, sign in zip(models, point.reshape(2, 12), (1., -1.)):
        signal, jac = model(x)
        gradient = sign*(weights@jac)
        curvature = model.curvature(weights)
        # For any y in the ball, f(y) >= f(x) + g.(y-x) - L |y-x|^2/2.
        # The concave quadratic reaches its minimum on the boundary.
        lower += (sign*(weights@signal) - gradient@x
                  - .5*curvature*(radius**2+x@x)
                  - radius*np.linalg.norm(gradient+curvature*x))
    if not np.isfinite(lower):
        raise ValueError("Invalid projected distance")
    return max(0., float(lower))


def gaussian_risk(lower, upper):
    """Worst-case error bounds for known common covariance and a shared separating direction."""
    if not 0 <= lower <= upper or not np.isfinite(upper):
        raise ValueError("Invalid projected gap or feasible distance")
    return dict(minimum=.5*erfc(upper/sqrt(8.)), maximum=.5*erfc(lower/sqrt(8.)))


def joint_profiles(models, chol, basis, limits=(.25, .5, 1., 2.)):
    """Bounds on profile distances with separate equal per-disc third-harmonic RMS caps."""
    names = ("qumond", "nfw_plus_baryons")
    if set(models) != set(names):
        raise ValueError("Expected both gravity models")
    def residual(x):
        q, jq = models[names[0]](x[:12])
        h, jh = models[names[1]](x[12:])
        return solve_triangular(chol, np.column_stack((q-h, jq, -jh)), lower=True)

    def objective(x):
        block = residual(x)
        r = block[:, 0]
        return .5*float(r@r), block[:, 1:].T@r

    def feasible(x, radius):
        vectors = x.reshape(2, 12)
        return (vectors/np.maximum(1., np.linalg.norm(vectors, axis=1)/radius)[:, None]).ravel()

    def constraints(x):
        return 1.-np.sum(x.reshape(2, 12)**2, axis=1)

    def gradients(x):
        return -2*np.stack((np.r_[x[:12], np.zeros(12)], np.r_[np.zeros(12), x[12:]]))

    best = np.zeros(24)
    initial = best_value = objective(best)[0]
    ordered = [models[name] for name in names]
    origin = best.copy()
    initial_direction = residual(origin)[:, 0]
    rows = []
    previous = 0.
    for limit in limits:
        if not np.isfinite(limit) or limit <= previous:
            raise ValueError("Require increasing positive RMS limits")
        previous = limit
        radius = np.sqrt(6.)*limit
        # Work in two unit balls. Retain the previous feasible witness if the
        # optimizer stalls, and re-evaluate after projecting any overshoot.
        def scaled(y):
            value, gradient = objective(radius*y)
            return value, radius*gradient
        fit = minimize(scaled, best/radius, jac=True, method="SLSQP",
                       constraints=dict(type="ineq", fun=constraints, jac=gradients),
                       options=dict(maxiter=60, ftol=1e-10))
        if not np.isfinite(fit.x).all():
            raise ValueError("Nonfinite fitted flow")
        trial = feasible(radius*fit.x, radius)
        value = objective(trial)[0]
        if not np.isfinite(value):
            raise ValueError("Nonfinite profile norm")
        improved = value < best_value
        if improved:
            best, best_value = trial, value
        flows = {}
        for name, x in zip(names, best.reshape(2, 12)):
            flows[name] = dict(flux_parameters_kms=x.tolist(),
                               knot_rms_kms=float(np.linalg.norm(x)/np.sqrt(6.)),
                               peak_added_los_kms=float(np.max(abs(basis@x))))
        upper = float(np.sqrt(2*best_value))
        lower = max(projected_floor(ordered, chol, origin, initial_direction, radius),
                    projected_floor(ordered, chol, best, residual(best)[:, 0], radius))
        if lower > upper+1.e-9*max(1., upper):
            raise ValueError("Projected lower bound exceeds feasible distance")
        rows.append(dict(per_disc_cap_kms=limit, feasible_norm=upper, lower_norm=min(lower, upper),
                         gaussian_minimax_error=gaussian_risk(min(lower, upper), upper),
                         optimizer_success=bool(fit.success), optimizer_message=str(fit.message),
                         evaluations=int(fit.nfev), improved=bool(improved), flows=flows,
                         differential_knot_rms_kms=float(np.linalg.norm(best[:12]-best[12:])/np.sqrt(6.))))
    return dict(zero_flow_norm=float(np.sqrt(2*initial)), bounds=rows)


def profile_inputs(meta,matrix,sample):
    radii,fields = load_fields("natural")
    weights,flux,r,phi,inc = emitting_pixels(meta,matrix,sample)
    basis = flow_basis(r,phi,inc)
    drift = tracer(RINGS,8.,77.,1.2)[1]
    theta = np.arange(64)*np.pi/32
    base = {}
    for name in ("qumond","nfw_plus_baryons"):
        speed = streams(radii,fields[name],drift,1.)
        # Cancel the original azimuthal third mode before adding a divergence-free pair.
        third = speed@(2*np.exp(-3j*theta)/len(theta))
        speed -= (third[:,None]*np.exp(3j*theta)).real
        base[name] = project(speed,r,phi,inc,0.)
    return weights,flux,basis,base


def experiment(meta,matrix,sample,velocity,widths,centres,spatial,spectral,seed):
    weights,flux,basis,base = profile_inputs(meta,matrix,sample)
    noise = (np.linalg.cholesky(spatial)@np.random.default_rng(seed).standard_normal(
        (len(centres),len(velocity)))@np.linalg.cholesky(spectral).T)
    rows, joint = [], []
    for align in (False,True):
        for halfwidth in (16.,24.):
            models = {}
            for name,los in base.items():
                models[name],chol,a,c = channel_model(weights,flux,los,basis,velocity,widths,
                    centres,halfwidth,spatial,spectral,align)
            joint.append(dict(align=align, halfwidth_kms=halfwidth, channels=len(a),
                              **joint_profiles(models,chol,basis)))
            for truth,generator in models.items():
                clean = generator(np.zeros(12))[0]
                for noisy in (False,True):
                    data = clean+noise[a,c] if noisy else clean
                    fits = {name:refit(model,chol,data) for name,model in models.items()}
                    for fit in fits.values():
                        shift = basis@fit["flux_parameters_kms"]
                        fit["peak_added_los_kms"] = float(np.max(abs(shift)))
                    rows.append(dict(align=align,halfwidth_kms=halfwidth,injected=truth,
                                     noisy=noisy,channels=len(a),fits=fits))
    return dict(seed=seed,rows=rows,joint_profiles=joint)
