"""Periodic finite-volume QUMOND reference on a cubic grid."""
import numpy as np
from scipy.fft import irfftn, rfftn


def forces(rhs, a0, *, return_extra=False, external=None):
    """Return periodic internal fields. external is a constant Newtonian acceleration."""
    if external is not None:
        external = np.asarray(external, dtype=float)
        if external.shape != (3,) or not np.isfinite(external).all():
            raise ValueError("expected three finite external acceleration components")
    N = rhs.shape[0]
    assert N%2==0 and rhs.shape==(N,)*3 and a0>0
    k = -4*N**2*np.sin(np.pi*np.arange(N)/N)**2
    lap = k[:,None,None] + k[None,:,None] + k[None,None,:N//2+1]
    lap[0,0,0] = 1

    def solve(source):
        modes = rfftn(source)/lap
        modes[0,0,0] = 0
        p = irfftn(modes)
        check = sum(np.roll(p,1,i)+np.roll(p,-1,i)-2*p for i in range(3))*N**2
        err = np.linalg.norm(check-source)/np.linalg.norm(source)
        assert err < 1e-9
        g = np.array([(np.roll(p,1,i)-np.roll(p,-1,i))*(N/2) for i in range(3)])
        return p,g,err

    pn,gn,en = solve(rhs)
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
    _,gq,eq = solve(rhs+extra)

    if return_extra:
        return gn,gq,en,eq,extra
    return gn,gq,en,eq
