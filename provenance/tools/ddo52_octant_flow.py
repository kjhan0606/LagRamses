"""How much coherent in-plane streaming can imitate a fixed centroid difference?"""
import numpy as np


def design(weights, radius, theta, inc, knots, order):
    """Piecewise linear radial coefficients, held constant outside the knots."""
    radius, theta, knots = map(np.asarray,(radius,theta,knots))
    if (order not in (2,3) or knots.shape!=(3,) or not np.all(np.diff(knots)>0)
            or radius.ndim!=1 or theta.ndim!=1 or not 0<inc<np.pi/2
            or weights.shape!=(24,len(radius)*len(theta))
            or not np.allclose(np.asarray(weights.sum(axis=1)).ravel(),1.,atol=1e-12,rtol=0)
            or not np.all(weights.data>=0)):
        raise ValueError("Invalid projected streaming grid")
    radial = np.column_stack([np.interp(radius,knots,row) for row in np.eye(3)])
    angular = np.column_stack([np.sin(inc)*p*f(m*theta) for m in range(1,order+1)
                               for p in (np.cos(theta),np.sin(theta)) for f in (np.cos,np.sin)])
    # Build one radial block at a time, without a dense tracer-by-coefficient matrix.
    return np.hstack([weights@((c[:,None,None]*angular).reshape(weights.shape[1],-1))
                      for c in radial.T])


def fit(matrix, target, rotation=None):
    """Minimum knot RMS among least-squares solutions with a free systemic velocity."""
    target = np.asarray(target,float)
    if (target.shape!=(24,) or matrix.shape not in ((24,24),(24,36))
            or not np.isfinite(target).all() or not np.isfinite(matrix).all()):
        raise ValueError("Expected 24 finite centroid differences")
    nuisance = np.ones((24,1))
    if rotation is not None:
        if rotation.shape!=(24,3) or not np.isfinite(rotation).all():
            raise ValueError("Expected three projected rotation columns")
        nuisance = np.column_stack([nuisance,rotation])
    inverse = np.linalg.pinv(nuisance,rcond=1.e-10)
    remove = np.eye(24)-nuisance@inverse
    a,y = remove@matrix,remove@target
    u,s,vh = np.linalg.svd(a,full_matrices=False)
    # Retain the singular spectrum to diagnose unresolved directions.
    keep = s>1.e-10*max(1.,s[0])
    projected = u[:,keep].T@y
    coeff = vh[keep].T@(projected/s[keep])
    extra = inverse@(target-matrix@coeff)
    residual = target-nuisance@extra-matrix@coeff
    blocks = coeff.reshape(3,-1)
    # Azimuthal RMS of the vector speed by Fourier orthogonality.
    rms = np.linalg.norm(blocks,axis=1)/np.sqrt(2.)
    return dict(rank=int(keep.sum()),singular_values=s.tolist(),systemic_kms=float(extra[0]),
                rotation_shifts_kms=extra[1:].tolist(),
                knot_vector_rms_kms=rms.tolist(),joint_rms_kms=float(np.linalg.norm(rms)/np.sqrt(3.)),
                residual_kms=residual.tolist(),max_abs_residual_kms=float(np.max(abs(residual))),
                coefficients_kms=blocks.tolist())


def streaming(weights, radius, theta, inc, knots, target):
    basis = np.column_stack([np.interp(radius,knots,row) for row in np.eye(3)])
    rotation = np.column_stack([weights@np.outer(c,np.sin(inc)*np.cos(theta)).ravel()
                                for c in basis.T])
    t = np.log(knots[1]/knots[0])/np.log(knots[2]/knots[0])
    bend = np.kron([t-1,1.,-t],(-1.)**np.arange(8)/8)
    result = {}
    for m in (2,3):
        matrix = design(weights,radius,theta,inc,knots,m)
        for label,extra in (("fixed",None),("free_rotation",rotation)):
            row = fit(matrix,target,extra)
            row["residual_bend_kms"] = float(bend@row["residual_kms"])
            result[f"{label}_m1_to_{m}"] = row
    return result
