"""Joint spherical halo test on azimuthally averaged radial and restoring forces."""
import numpy as np


def fit(radius, projection, excess):
    """Minimax component error for nonnegative, nonincreasing spherical density.

    A component is projection * GM(<r)/r^2. Sort by volume, merge repeated
    radii, and construct the least concave nondecreasing mass above all
    lower limits. The origin has zero mass.
    """
    r,p,g = (np.asarray(a,float) for a in (radius,projection,excess))
    if (r.ndim!=1 or not r.size or r.shape!=p.shape or r.shape!=g.shape
            or not np.isfinite([r,p,g]).all() or np.any(r<=0) or np.any((p<=0)|(p>1))):
        raise ValueError("Expected finite forces and positive component projections")
    unique,index = np.unique(r,return_inverse=True)
    x = np.r_[0.,unique**3]
    factor = r**2/p
    if not np.all(np.diff(x)>0) or not np.isfinite(x).all() or not np.isfinite(factor).all():
        raise ValueError("Unresolved spherical volumes")

    def candidate(e):
        lower = np.zeros_like(x)
        np.maximum.at(lower,index+1,(g-e)*factor)
        lower = np.maximum.accumulate(lower)
        hull = []
        for j in range(len(x)):
            while len(hull)>1:
                a,b = hull[-2:]
                if (lower[b]-lower[a])*(x[j]-x[b]) > (lower[j]-lower[b])*(x[b]-x[a]):
                    break
                hull.pop()
            hull.append(j)
        mass = np.interp(x,x[hull],lower[hull])[1:]
        if np.any(mass[index]>(g+e)*factor):
            return None
        return mass

    lo,hi = 0.,float(np.max(abs(g)))
    mass = candidate(0.)
    if mass is not None:
        hi = 0.
    else:
        mass = candidate(hi)
        for _ in range(52):
            mid = .5*(lo+hi)
            trial = candidate(mid)
            if trial is None:
                lo = mid
            else:
                hi,mass = mid,trial
    error = np.max(abs(mass[index]/factor-g))
    if error>hi+1.e-12*np.max(abs(g)):
        raise ArithmeticError("Invalid spherical mass witness")
    return dict(min_component_error_m_s2=hi,radii_kpc=unique.tolist(),
                inward_m_s2=(mass/unique**2).tolist())


def joint(radii, heights, midplane, radial, restoring):
    """Add mirrored vertical means before including off-plane radial means."""
    r,h = map(np.asarray,(radii,heights))
    if (r.ndim!=1 or h.ndim!=1 or not len(h) or np.any(h<=0)
            or np.shape(midplane)!=r.shape or np.shape(radial)!=(len(h),len(r))
            or np.shape(restoring)!=np.shape(radial)):
        raise ValueError("Invalid mirror grid")
    s = np.hypot(r,h[:,None])
    radius,p,g = r,np.ones_like(r),np.asarray(midplane)
    out = dict(midplane=fit(radius,p,g))
    for key,proj,values in (("with_vertical",h[:,None]/s,restoring),("all_components",r/s,radial)):
        radius = np.r_[radius,s.ravel()]
        p = np.r_[p,proj.ravel()]
        g = np.r_[g,np.ravel(values)]
        out[key] = fit(radius,p,g)
    return out
