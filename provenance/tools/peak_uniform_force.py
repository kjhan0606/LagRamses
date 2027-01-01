"""Periodic finite-volume QUMOND reference on a cubic grid."""
import numpy as np
from scipy.fft import irfftn, rfftn


def _laplacian(n):
    k = -4*n**2*np.sin(np.pi*np.arange(n)/n)**2
    lap = k[:, None, None] + k[None, :, None] + k[None, None, :n//2+1]
    lap[0, 0, 0] = 1
    return lap


def _solve(source, lap):
    n = len(source)
    modes = rfftn(source)/lap
    modes[0, 0, 0] = 0
    potential = irfftn(modes)
    check = sum(np.roll(potential, 1, i)+np.roll(potential, -1, i)-2*potential for i in range(3))*n**2
    error = np.linalg.norm(check-source)/np.linalg.norm(source)
    assert error < 1.e-9
    acceleration = np.array([(np.roll(potential, 1, i)-np.roll(potential, -1, i))*(n/2) for i in range(3)])
    return potential, acceleration, error


def periodic_acceleration(source):
    """Solve one linear Poisson equation after removing the periodic zero mode."""
    n = len(source)
    assert n > 0 and n % 2 == 0 and source.shape == (n,)*3
    zero_mean = source - source.mean()
    if not np.any(zero_mean):
        return np.zeros((3, *source.shape), dtype=zero_mean.dtype), 0.
    _, acceleration, error = _solve(zero_mean, _laplacian(n))
    return acceleration, float(error)


def forces(rhs, a0, *, return_extra=False, external=None):
    """Return periodic internal fields. external is a constant Newtonian acceleration."""
    if external is not None:
        external = np.asarray(external, dtype=float)
        if external.shape != (3,) or not np.isfinite(external).all():
            raise ValueError("expected three finite external acceleration components")
    N = rhs.shape[0]
    assert N%2==0 and rhs.shape==(N,)*3 and a0>0
    lap = _laplacian(N)
    pn,gn,en = _solve(rhs, lap)
    extra = np.zeros_like(rhs)
    for i in range(3):
        normal = (np.roll(pn,-1,i)-pn)*N
        if external is None:
            mag = np.sqrt(normal**2 + sum((.5*(v+np.roll(v,-1,i)))**2 for j,v in enumerate(gn) if j!=i))
        else:
            # normal is +grad(phi), whereas gn is -grad(phi).
            normal -= external[i]
            mag = np.sqrt(normal**2 + sum((.5*(v+np.roll(v,-1,i))+external[j])**2
                                           for j,v in enumerate(gn) if j!=i))
        ratio = np.divide(a0,mag,out=np.zeros_like(mag),where=mag>0)
        flux = normal*2*ratio/(1+np.sqrt(1+4*ratio))
        extra += (flux-np.roll(flux,1,i))*N
    assert abs(extra.sum()) < 1e-12*np.abs(extra).sum()
    _,gq,eq = _solve(rhs+extra, lap)

    if return_extra:
        return gn,gq,en,eq,extra
    return gn,gq,en,eq
