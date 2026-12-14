"""Minimum m=3 streaming for one beam bend under linear tracer continuity."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.ndimage import map_coordinates


def polar_gas(gas, r, theta):
    """Prepared map rows increase along y. Pixel width is 0.125 kpc."""
    if gas.shape!=(256,256) or not np.all(np.isfinite(gas)&(gas>=0)):
        raise ValueError("Invalid gas map")
    coords = 127.5+r[None,:,None]*np.stack([np.sin(theta),np.cos(theta)])[:,None,:]/.125
    return map_coordinates(gas,coords,order=1,mode="constant",cval=0.)


def modes(r, theta, gas, circular, knots, *, hermite=False):
    """Affine columns: fixed correction, pattern speed, real and imaginary flux knots."""
    sigma = gas.mean(axis=1)
    if not np.all(sigma>0) or np.any(r<=0) or len(knots)!=3 or not np.all(np.diff(knots)>0):
        raise ValueError("Missing density or invalid radial nodes")
    phase = 2*np.exp(-3j*theta)
    contrast = (gas@phase)/len(theta)/sigma
    background = circular.mean(axis=1)
    third = circular@phase/len(theta)
    # Real field = Re(amplitude exp(3i theta)). F = R Sigma0 u_R.
    # F' + 3i Sigma0 [v_phi,3 + (V0 - R Omega_p) contrast] = 0.
    count = 6 if hermite else 3
    u = np.zeros((len(r),2+2*count),complex)
    v = np.zeros_like(u)
    v[:,0] = -third-background*contrast
    v[:,1] = r*contrast
    if hermite:
        # Independent flux and derivative at each knot. Continue each
        # terminal cubic through the beam margin to retain the quadratic subspace.
        spline = CubicHermiteSpline(knots,np.eye(6)[:3],np.eye(6)[3:])
        flux,derivative = spline(r),spline(r,1)
    else:
        flux,derivative = np.empty((len(r),3)),np.empty((len(r),3))
        for j,x in enumerate(knots):
            y,z = np.delete(knots,j)
            norm = (x-y)*(x-z)
            flux[:,j] = (r-y)*(r-z)/norm
            derivative[:,j] = (2*r-y-z)/norm
    for k,component in enumerate((1,1j)):
        cols = slice(2+k*count,2+(k+1)*count)
        u[:,cols] = component*flux/(r*sigma)[:,None]
        v[:,cols] = 1j*component*derivative/(3*sigma[:,None])
    return u,v,contrast


def constrained_minimum(speed, bend, target):
    """Minimize ||speed @ [1,x]|| subject to one signed bend constraint."""
    a,b = speed[:,1:],speed[:,0]
    _,s,vh = np.linalg.svd(a,full_matrices=False)
    if s[-1]<=1e-12*s[0]:
        raise ValueError("Unidentifiable flow parameters")
    transform = vh.T/s
    unconstrained = -(a@transform).T@b
    response = bend[1:]@transform
    norm = np.linalg.norm(response)
    if norm<1.e-12:
        raise ValueError("No resolved bend response")
    correction = (target-bend[0]-response@unconstrained)/norm
    x = transform@(unconstrained+correction*response/norm)
    result = np.r_[1.,x]
    np.testing.assert_allclose(bend@result,target,atol=1e-9,rtol=1e-10)
    return result


def measure_flow(r, theta, gas, circular, knots, inc, weights, coeff, target, *, qumond=None):
    # Evaluate full circles only at radii touching the beam.
    use = np.unique(weights.indices//len(theta))
    if not np.all(np.isfinite(circular[use])):
        return dict(status="incomplete_circular_ring")
    nodes = np.argmin(abs(r[use,None]-knots),axis=0)
    np.testing.assert_allclose(r[use][nodes],knots,rtol=1.e-12)
    if np.any(gas[use].mean(axis=1)<=0):
        return dict(status="empty_ring")
    normalization = gas[use[nodes]].mean()
    w = weights[:,(use[:,None]*len(theta)+np.arange(len(theta))).ravel()]
    phase = np.exp(3j*theta)

    def basis(field,hermite=False):
        u,v,contrast = modes(r[use],theta,gas[use]/normalization,field[use],knots,hermite=hermite)
        speed = np.vstack([u[nodes].real,u[nodes].imag,v[nodes].real,v[nodes].imag])/np.sqrt(6.)
        design = np.column_stack([w@np.real(np.sin(inc)*phase*(
            u[:,j,None]*np.sin(theta)+v[:,j,None]*np.cos(theta))).ravel() for j in range(u.shape[1])])
        return u,v,contrast,speed,design

    u,v,contrast,speed,design = basis(circular)
    pattern_known = np.linalg.norm(speed[:,1])>=1.e-12
    if pattern_known:
        solution = constrained_minimum(speed,coeff@design,coeff@target)
    elif np.linalg.norm(design[:,1])<1.e-12:
        # Axisymmetric or m=3-free tracer. Omega drops out of both norms.
        reduced = constrained_minimum(np.delete(speed,1,axis=1),
            np.delete(coeff@design,1),coeff@target)
        solution = np.insert(reduced,1,0.)
    else:
        return dict(status="unresolved_pattern_speed")
    residual = target-design@solution
    residual -= residual.mean()
    radial,tangential = u@solution,v@solution
    rms = np.sqrt((abs(radial)**2+abs(tangential)**2)/2)
    result = dict(status="ok",pattern_kms_per_kpc=float(solution[1]) if pattern_known else None,
                flux_density_normalization=float(normalization),
                peak_ring_rms_kms=float(rms.max()),
                peak_ring_rms_over_circular=float(np.max(rms/circular[use].mean(axis=1))),
                knot_rms_kms=float(np.linalg.norm(speed@solution)),
                radial_flux_real_imag=solution[2:].reshape(2,3).tolist(),
                density_m3_amplitude=abs(contrast[nodes]).tolist(),
                density_m3_phase_rad=np.angle(contrast[nodes]).tolist(),
                peak_density_m3_amplitude=float(abs(contrast).max()),
                residual_bend_kms=float(coeff@residual),
                residual_centroids_kms=residual.tolist(),
                max_abs_residual_kms=float(abs(residual).max()))

    if qumond is not None:
        if not np.all(np.isfinite(qumond[use])):
            result["paired"] = dict(status="incomplete_qumond_ring")
        else:
            uq,vq,_,sq,dq = basis(qumond)
            pair = result["paired"] = paired_flow(speed,design,sq,dq,coeff,target)
            for field,key,rad,tan in ((circular,"nfw",u,v),(qumond,"qumond",uq,vq)):
                params = np.r_[1.,pair["pattern_kms_per_kpc"] or 0.,pair[key]["flux"]]
                values = np.sqrt((abs(rad@params)**2+abs(tan@params)**2)/2)
                pair[key]["peak_ring_rms_over_circular"] = float(np.max(values/field[use].mean(axis=1)))
            uh,vh,_,sh,dh = basis(circular,True)
            vq_quad = vq
            _,vq,_,sq,dq = basis(qumond,True)
            flexible = result["paired_hermite"] = paired_flow(sh,dh,sq,dq,coeff,target)
            # The half-difference cancels the unconstrained common pattern speed.
            x = .5*np.subtract(flexible["nfw"]["flux"],flexible["qumond"]["flux"])
            ur = uh[:,2:]@x
            vt = .5*(vh[:,0]-vq[:,0])+vh[:,2:]@x
            flexible["peak_half_difference_rms_kms"] = float(np.sqrt(
                (abs(ur)**2+abs(vt)**2)/2).max())
            # Check the cost away from the three knots too. A knot minimum can
            # leave rapidly varying, unphysical speeds within a beam.
            for fit,rad,tan,tan_q in ((pair,u,v,vq_quad),(flexible,uh,vh,vq)):
                for item in fit["ring_fits"].values():
                    delta = np.asarray(item["half_flux_difference"])
                    dr = 2*rad[:,2:]@delta
                    dt = tan[:,0]-tan_q[:,0]+2*tan[:,2:]@delta
                    profile = np.sqrt((abs(dr)**2+abs(dt)**2)/2)
                    item["peak_differential_rms_kms"] = float(profile.max())
                    item["peak_radius_kpc"] = float(r[use][np.argmax(profile)])
                    np.testing.assert_allclose(np.sqrt(np.mean(profile[nodes]**2)),
                        item["differential_knot_rms_kms"],atol=1e-9)
            for name in ("centroid_fit","antipodal_fit"):
                if flexible[name]["residual_rms_kms"]>pair[name]["residual_rms_kms"]+1e-8:
                    raise ValueError("Nested radial fits disagree at numerical rank cutoff")
            if flexible["joint_rms_kms"]>pair["joint_rms_kms"]+1e-8:
                raise ValueError("Flexible flux did not admit quadratic solution")
    return result


def fit_ring_constraints(half, response, base, mean_cost):
    """Least residual, then minimum joint speed in the remaining flux null space."""
    def observables(a):
        rings = a.reshape((3,8)+a.shape[1:])
        pairs = .5*(rings[:,:4]+rings[:,4:])
        centered = pairs-pairs.mean(axis=1,keepdims=True)
        alternating = (centered[:,0]-centered[:,1]+centered[:,2]-centered[:,3])/4
        return alternating,centered.reshape((12,)+a.shape[1:])

    result = {}
    for name,design,y in zip(("alternating","even_shape"),observables(response),observables(base)):
        # Retain the right null space even for three constraints and twelve unknowns.
        u,s,vh = np.linalg.svd(design,full_matrices=True)
        rank = int(np.count_nonzero(s > 1e-10*s[0]))
        x = vh[:rank].T@((u[:,:rank].T@y)/s[:rank])
        null = vh[rank:].T
        cost = half[:,1:]
        if null.shape[1]:
            adjustment = np.linalg.lstsq(cost@null,-half[:,0]-cost@x,rcond=1e-12)[0]
            x += null@adjustment
        residual = y-design@x
        speed = half[:,0]+cost@x
        result[name] = dict(rank=rank,singular_values=s.tolist(),
            residual_rms_kms=float(np.sqrt(np.mean(residual**2))),
            max_abs_residual_kms=float(np.max(abs(residual))),
            residual_kms=residual.tolist(),half_flux_difference=x.tolist(),
            differential_knot_rms_kms=float(2*np.linalg.norm(speed)),
            joint_knot_rms_kms=float(np.hypot(mean_cost,np.linalg.norm(speed))))
    return result


def paired_flow(sn, dn, sq, dq, coeff, target):
    """Match a bend with one density pattern, one speed and separate radial fluxes."""
    # Each matrix acts on [1, Omega, real and imaginary flux data]. Only the
    # inhomogeneous column depends on the circular field.
    np.testing.assert_allclose(sn[:,1:],sq[:,1:],rtol=0,atol=1e-13)
    np.testing.assert_allclose(dn[:,1:],dq[:,1:],rtol=0,atol=1e-13)
    # Change variables to mean and half-difference of the two corrections.
    # The squared joint RMS is the sum of their two squared norms.
    mean = (sn+sq)/2
    if mean.shape[1]==14:
        # Arbitrary slopes can absorb any Omega shift at all three knots.
        # Choose zero only to report one representative of the mean flux.
        common = np.r_[1.,0.,np.linalg.solve(mean[:,2:],-mean[:,0])]
        pattern = None
    else:
        common = np.r_[1.,np.linalg.lstsq(mean[:,1:],-mean[:,0],rcond=1e-12)[0]]
        pattern = float(common[1]) if np.linalg.norm(mean[:,1])>=1.e-12 else None
    half = np.column_stack([.5*(sn[:,0]-sq[:,0]),sn[:,2:]])
    # Q - N after continuity = base - 2 D (F_N - F_Q)/2.
    # The common Omega dependence has cancelled at every aperture.
    base = target+dq[:,0]-dn[:,0]
    response = 2*dn[:,2:]
    bend = np.r_[0.,coeff@response]
    diff = constrained_minimum(half,bend,coeff@base)
    xn,xq = common.copy(),common.copy()
    xn[2:] += diff[1:]
    xq[2:] -= diff[1:]
    residual = target+dq@xq-dn@xn
    np.testing.assert_allclose(residual,base-response@diff[1:],atol=1e-10)
    residual -= residual.mean()
    # Separate least-squares test of all 24 measurements, without a bend constraint.
    centered = response-response.mean(axis=0)
    y = base-base.mean()
    x,_,rank,s = np.linalg.lstsq(centered,y,rcond=1e-10)
    unmatched = y-centered@x
    # Antipodal averages discard the odd circular component for point
    # samples. Fit separately since asymmetric beam weights mix parities.
    def even(v):
        rings = v.reshape((3,8)+v.shape[1:])
        return (.5*(rings[:,:4]+rings[:,4:])).reshape((12,)+v.shape[1:])
    xe,_,rank_e,se = np.linalg.lstsq(even(centered),even(y),rcond=1e-10)
    even_residual = even(y)-even(centered)@xe
    def norm(v):
        return float(np.linalg.norm(v))
    return dict(status="ok",pattern_kms_per_kpc=pattern,
                nfw=dict(flux=xn[2:].tolist(),knot_rms_kms=norm(sn@xn)),
                qumond=dict(flux=xq[2:].tolist(),knot_rms_kms=norm(sq@xq)),
                joint_rms_kms=float(np.hypot(norm(mean@common),norm(half@diff))),
                residual_bend_kms=float(coeff@residual),residual_centroids_kms=residual.tolist(),
                ring_fits=fit_ring_constraints(half,response,base,norm(mean@common)),
                antipodal_fit=dict(rank=int(rank_e),singular_values=se.tolist(),
                    residual_rms_kms=float(norm(even_residual)/np.sqrt(12)),
                    residual_bend_kms=float(2*even(coeff)@even_residual),
                    residual_means_kms=even_residual.tolist(),half_flux_difference=xe.tolist()),
                centroid_fit=dict(rank=int(rank),singular_values=s.tolist(),
                    residual_rms_kms=norm(unmatched)/np.sqrt(len(y)),
                    residual_bend_kms=float(coeff@unmatched),
                    residual_centroids_kms=unmatched.tolist(),half_flux_difference=x.tolist()))
