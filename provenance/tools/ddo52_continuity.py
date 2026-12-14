"""Minimum m=3 streaming for one beam bend under linear tracer continuity."""
import numpy as np
from scipy.ndimage import map_coordinates


def polar_gas(gas, r, theta):
    """Prepared map rows increase along y. Pixel width is 0.125 kpc."""
    if gas.shape!=(256,256) or not np.all(np.isfinite(gas)&(gas>=0)):
        raise ValueError("Invalid gas map")
    coords = 127.5+r[None,:,None]*np.stack([np.sin(theta),np.cos(theta)])[:,None,:]/.125
    return map_coordinates(gas,coords,order=1,mode="constant",cval=0.)


def modes(r, theta, gas, circular, knots):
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
    u = np.zeros((len(r),8),complex)
    v = np.zeros_like(u)
    v[:,0] = -third-background*contrast
    v[:,1] = r*contrast
    for j,x in enumerate(knots):
        y,z = np.delete(knots,j)
        norm = (x-y)*(x-z)
        flux = (r-y)*(r-z)/norm
        derivative = (2*r-y-z)/norm
        for col,component in ((2+j,1),(5+j,1j)):
            u[:,col] = component*flux/(r*sigma)
            v[:,col] = 1j*component*derivative/(3*sigma)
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


def measure_flow(r, theta, gas, circular, knots, inc, weights, coeff, target):
    # Evaluate full circles only at radii touching the beam.
    use = np.unique(weights.indices//len(theta))
    if not np.all(np.isfinite(circular[use])):
        return dict(status="incomplete_circular_ring")
    nodes = np.argmin(abs(r[use,None]-knots),axis=0)
    np.testing.assert_allclose(r[use][nodes],knots,rtol=1.e-12)
    if np.any(gas[use].mean(axis=1)<=0):
        return dict(status="empty_ring")
    normalization = gas[use[nodes]].mean()
    u,v,contrast = modes(r[use],theta,gas[use]/normalization,circular[use],knots)
    # RMS vector speed averaged equally over the three knots and over angle.
    speed = np.vstack([u[nodes].real,u[nodes].imag,v[nodes].real,v[nodes].imag])/np.sqrt(6.)
    w = weights[:,(use[:,None]*len(theta)+np.arange(len(theta))).ravel()]
    phase = np.exp(3j*theta)
    design = np.column_stack([w@np.real(np.sin(inc)*phase*(
        u[:,j,None]*np.sin(theta)+v[:,j,None]*np.cos(theta))).ravel() for j in range(8)])
    if np.linalg.norm(speed[:,1])<1.e-12:
        return dict(status="unresolved_pattern_speed")
    solution = constrained_minimum(speed,coeff@design,coeff@target)
    residual = target-design@solution
    residual -= residual.mean()
    radial,tangential = u@solution,v@solution
    rms = np.sqrt((abs(radial)**2+abs(tangential)**2)/2)
    return dict(status="ok",pattern_kms_per_kpc=float(solution[1]),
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
