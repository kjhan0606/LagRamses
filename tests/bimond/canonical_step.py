"""Synthetic unit-box integrator for canonical two-sector kick and drift tests."""
import numpy as np


def advance(position, momentum, tau, dt, force, geometry, *, box=1.):
    """Endpoint impulses for dp/dtau=force, midpoint drift for B dx/dtau=A p-S.

    Arrays have shape (sector, particle, xyz). Geometry returns two positive
    homogeneous factors and a prescribed coordinate shift at the sampled points.
    """
    x,p = (np.asarray(v,float) for v in (position,momentum))
    if (x.ndim!=3 or x.shape[0]!=2 or x.shape[2]!=3 or x.shape[1]==0 or p.shape!=x.shape
            or not np.isfinite([x,p]).all() or not np.isfinite([tau,dt,box,tau+dt]).all()
            or box<=0 or tau+dt==tau or np.any((x<0)|(x>=1))):
        raise ValueError("Invalid periodic particle state or time interval")

    def kick(t,q):
        f = np.asarray(force(t,q),float)
        if f.shape!=x.shape or not np.isfinite(f).all():
            raise ValueError("Invalid canonical force")
        return .5*dt*f

    half = p+kick(tau,x)
    # Iterate on the unwrapped displacement so a periodic crossing cannot
    # relocate the midpoint to the other side of the domain.
    delta = np.zeros_like(x)
    for _ in range(32):
        factors,shift = geometry(tau+.5*dt,(x+.5*delta)%1.)
        a,s = np.asarray(factors,float),np.asarray(shift,float)
        if (a.shape!=(2,) or not np.all(np.isfinite(a)&(a>0))
                or s.shape!=x.shape or not np.isfinite(s).all()):
            raise ValueError("Invalid metric factors or chart shift")
        update = dt/box*(a[:,None,None]*half-s)
        if not np.isfinite(update).all():
            raise ValueError("Nonfinite particle drift")
        if np.max(abs(update-delta))<=2.e-15:
            break
        delta = update
    else:
        raise ArithmeticError("Shift midpoint failed to converge")
    end = (x+update)%1.
    final = half+kick(tau+dt,end)
    if not np.isfinite(final).all():
        raise ValueError("Nonfinite endpoint momentum")
    return end,final
