"""Minimax LOS mismatch for circular balance with a nonnegative spherical halo."""
import heapq

import numpy as np

from ngc1744_beam_null import M_PER_KPC, PROJECTION, RADII


def bound(los, baryons, radii, projection, *, tolerance=.001, limit=512, ordered=True):
    """Enclose the optimum over systemic velocity and nonnegative G M(<R), optionally ordered."""
    r = np.asarray(radii,float)
    p = np.asarray(projection,float)
    u = np.asarray(los,float)
    g = np.asarray(baryons,float)
    if (r.ndim!=1 or p.ndim!=1 or not r.size or not p.size or u.shape!=(2,len(r),len(p))
            or g.shape!=u.shape or not all(np.isfinite(a).all() for a in (r,p,u,g))
            or r[0]<=0 or np.any(np.diff(r)<=0) or np.any((p<=0)|(p>1))
            or not 0<tolerance<np.inf or limit<1):
        raise ValueError("Invalid ordered rings, projection, force, velocities or tolerance")
    # Condition the fit against a large common redshift. Use kpc and km/s.
    origin = float(np.median(u))
    u = u-origin
    sign = np.array([1.,-1.])[:,None,None]
    r = r[:,None]
    b = g*r*M_PER_KPC/1e6
    def least_mass(floor):
        m = np.maximum(0.,floor)
        return np.maximum.accumulate(m) if ordered else m

    minimum = least_mass((-b).max(axis=(0,2))*r[:,0])
    def predict(m):
        return sign*p*np.sqrt(np.maximum(0.,b+m[:,None]/r))

    def fixed(s):
        # Intersect per-sightline mass intervals on each ring. A prefix
        # maximum is the least nondecreasing vector above the lower bounds.
        w = sign*(u-s)
        lo = 0.
        mass = minimum
        hi = float(np.max(abs(u-s-predict(mass))))
        while hi-lo>tolerance/16:
            e = (hi+lo)/2
            lower = ((np.maximum(0.,w-e)/p)**2-b)*r
            upper = (((w+e)/p)**2-b)*r
            candidate = least_mass(lower.max(axis=(0,2)))
            if np.all(w+e>=0) and np.all(candidate<=upper.min(axis=(0,2))):
                hi,mass = e,candidate
            else:
                lo = e
        return lo,float(np.max(abs(u-s-predict(mass)))),mass

    _,best,mass = fixed(0.)
    velocity = 0.
    # No improving solution can violate either LOS sign constraint.
    left,right = float(u[1].max()-best),float(u[0].min()+best)
    queue = []
    def add(a,z):
        nonlocal best,mass,velocity
        mid = (a+z)/2
        lo,hi,m = fixed(mid)
        if hi<best:
            best,mass,velocity = hi,m,mid
        # Every velocity prediction shifts by the same amount under a
        # change of zero point. Minimization preserves the Lipschitz bound.
        heapq.heappush(queue,(max(0.,lo-(z-a)/2),a,z))

    add(left,right)
    splits = 0
    while best-queue[0][0]>tolerance and splits<limit:
        _,a,z = heapq.heappop(queue)
        mid = (a+z)/2
        add(a,mid)
        add(mid,z)
        splits += 1
    lower = min(best,queue[0][0])
    return dict(status="bounded" if best-lower<=tolerance else "loose_bounds",
                lower_kms=lower,upper_kms=best,feasible_vsys_kms=origin+velocity,
                feasible_GM_kpc_kms2=mass.tolist(),interval_splits=splits)


def ordering_cost(los, baryons, radii, projection, **settings):
    """Hold the common-velocity constraint fixed while relaxing only shell positivity."""
    full = bound(los,baryons,radii,projection,**settings)
    free = bound(los,baryons,radii,projection,ordered=False,**settings)
    # The fitted systemic velocity can differ, but each fit uses a single
    # zero point for every pair and ring. Compare optima, not fitted profiles.
    if free["lower_kms"]>full["upper_kms"]+1.e-10:
        raise ValueError("Inconsistent nested halo objectives")
    lo = max(0.,full["lower_kms"]-free["upper_kms"])
    hi = max(0.,full["upper_kms"]-free["lower_kms"])
    return dict(full,independent_ring_masses=free,
                ordering_cost_kms=dict(lower=lo,upper=hi,
                    resolved_positive=bool(lo>1.e-10)))


def forecast(complete, baryons, predictions):
    """Use the flux mask alone to register identical rings in every scenario."""
    if complete.shape!=(len(RADII),) or complete.dtype!=bool:
        raise ValueError("Expected one mask flag per ring")
    report = dict(radii_kpc=RADII[complete].tolist(),cases=[])
    for model,mode,values in predictions:
        row = dict(model=model,sampling=mode)
        if not complete.any():
            row["status"] = "no_complete_ring"
        elif not all(np.isfinite(v[:,complete]).all() for v in (values,baryons)):
            row["status"] = "unsupported"
        else:
            row.update(ordering_cost(values[:,complete],baryons[:,complete],RADII[complete],PROJECTION))
        report["cases"].append(row)
    return report
