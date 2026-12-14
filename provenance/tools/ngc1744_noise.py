"""Exact Gaussian noise moments for masked, fixed-flux LOS triplets."""
import numpy as np


def moments(mu, cov, linear, squared):
    """Rows of linear and squared weight y and y**2 separately, y ~ N(mu,cov)."""
    jac = 2*squared*mu
    return dict(los_cov=linear@cov@linear.T,
                accel_bias=squared@np.diag(cov),
                accel_cov2=jac@cov@jac.T,
                accel_cov4=2*squared@(cov*cov)@squared.T,
                los_accel_cov=linear@cov@jac.T)


def propagate(mu, valid, cov):
    from ngc1744_beam_null import RADII, PROJECTION, M_PER_KPC, contrast_weights
    shape = (2,len(RADII),len(PROJECTION))
    size = int(np.prod(shape))
    if (mu.shape != (size,) or valid.shape != mu.shape or cov.shape != (size,size)
            or not np.isfinite(mu[valid]).all() or not np.isfinite(cov).all()):
        raise ValueError("Invalid beam velocity or covariance")
    indices,w = contrast_weights(np.log10(RADII),2)
    keep = valid.reshape(shape).all(axis=(0,2))[indices].all(axis=1)
    radial = np.zeros((len(indices),len(RADII)))
    radial[np.arange(len(indices))[:,None],indices] = w
    linear = np.broadcast_to(radial[keep,None,:,None]/len(PROJECTION),(keep.sum(),*shape))
    scale = 1.e6/(RADII[:,None]*M_PER_KPC*PROJECTION**2)
    squared = linear*scale*np.array([1.,-1.])[:,None,None]
    linear = linear.reshape(keep.sum(),size)
    squared = squared.reshape(keep.sum(),size)
    result = dict(triplets_kpc=RADII[indices[keep]], **moments(
        np.where(valid,mu,0.),cov,linear,squared))

    # Overlapping triplets have different sample means. Project both
    # sides of every cross-covariance block, preserving shared samples.
    n = int(keep.sum())
    width = shape[0]*indices.shape[1]*shape[2]
    ids = np.arange(size).reshape(shape)[:,indices[keep],:].transpose(1,0,2,3).reshape(n,width)
    block = cov[np.ix_(ids.ravel(),ids.ravel())].reshape(n,width,n,width)
    block = block-block.mean(axis=1,keepdims=True)
    block -= block.mean(axis=3,keepdims=True)
    sample = mu[ids]
    rows = np.arange(n)[:,None]
    s = squared[rows,ids]
    jac = 2*s*(sample-sample.mean(axis=1,keepdims=True))
    # The LOS contrast already annihilates a common offset.
    result.update(
        centered_accel_bias=np.einsum("ia,iaia->i",s,block),
        centered_accel_cov2=np.einsum("ia,iajb,jb->ij",jac,block,jac),
        centered_accel_cov4=2*np.einsum("ia,iajb,jb->ij",s,block*block,s),
        los_centered_accel_cov=np.einsum("ia,iajb,jb->ij",linear[rows,ids],block,jac))
    return result


def beam_covariance(points, beam, weights):
    """Smooth unit white noise by the fine beam before applying centroid weights.

    Work on a common unmasked lattice in beam principal coordinates. A sparse
    Gram matrix avoids allocating the dense covariance of all fine pixels.
    """
    from scipy.sparse import csr_matrix
    if (points.shape != (weights.shape[1],2) or not np.isfinite(points).all()
            or beam.shape != (2,2) or not np.isfinite(beam).all()
            or not np.allclose(beam,beam.T) or np.linalg.eigvalsh(beam).min() <= 0):
        raise ValueError("Invalid pixel geometry or fine restoring beam")
    active = np.flatnonzero(weights.getnnz(axis=0))
    if not active.size:
        return np.zeros((weights.shape[0],)*2)
    step = .75
    centres = np.linalg.solve(np.linalg.cholesky(beam),points[active].T).T / step
    # Include sky beyond the mask. Five beam sigmas fit inside seven steps.
    nearest = np.rint(centres).astype(np.int64)
    origin = nearest.min(axis=0)-7
    width,height = nearest.max(axis=0)-origin+8
    dx,dy = np.mgrid[-7:8,-7:8].reshape(2,-1)
    # Accumulate blocks so no dense pixel-by-pixel array is needed.
    projected = csr_matrix((weights.shape[0],int(width*height)))
    used = weights[:,active].tocsc()
    for start in range(0,len(active),2048):
        block = slice(start,start+2048)
        x,y = (nearest[block]-origin).T
        fx,fy = (centres[block]-nearest[block]).T
        r2 = step**2*((fx[:,None]-dx)**2+(fy[:,None]-dy)**2)
        i,j = np.nonzero(r2<=25.)
        site = (y[i]+dy[j])*width+x[i]+dx[j]
        values = np.exp(-.5*r2[i,j])
        values /= np.sqrt(np.bincount(i,weights=values**2))[i]
        kernel = csr_matrix((values,(i,site)),shape=(len(x),int(width*height)))
        projected += used[:,block].tocsr()@kernel
    return (projected@projected.T).toarray()
