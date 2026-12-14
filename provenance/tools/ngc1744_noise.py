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
    return dict(triplets_kpc=RADII[indices[keep]], **moments(
        np.where(valid,mu,0.),cov,linear,squared))
