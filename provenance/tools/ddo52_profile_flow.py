"""Noise-weighted line-profile injection with continuity-constrained m=3 refits."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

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


def experiment(meta,matrix,sample,velocity,widths,centres,spatial,spectral,seed):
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
    noise = (np.linalg.cholesky(spatial)@np.random.default_rng(seed).standard_normal(
        (len(centres),len(velocity)))@np.linalg.cholesky(spectral).T)
    rows = []
    for align in (False,True):
        for halfwidth in (16.,24.):
            models = {}
            for name,los in base.items():
                models[name],chol,a,c = channel_model(weights,flux,los,basis,velocity,widths,
                    centres,halfwidth,spatial,spectral,align)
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
    return dict(seed=seed,rows=rows)
