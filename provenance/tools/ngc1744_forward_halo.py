"""Bracket cold spherical-halo mismatch after flux-weighted velocity mixing."""
import numpy as np
from scipy.sparse import csr_matrix, hstack, vstack
from scipy.optimize import isotonic_regression, linprog

from ngc1744_beam_null import KPC_PER_ARCSEC, M_PER_KPC


def envelope(weights, r, p, b, target, *, bins=128, shift=0.):
    """Relax sqrt(GM+B) within ordered radial groups. Return a numerical LP lower bound."""
    # A shared nonnegative shift preserves mass ordering. With t^2=GM+shift,
    # sqrt(t^2+B-shift)-t decreases in magnitude as t increases.
    radii, inverse = np.unique(r, return_inverse=True)
    group = inverse*min(bins,len(radii))//len(radii)
    n = int(group.max())+1
    # Each group has a first and last t. No upper cap or mass interpolation.
    # A singleton shares its two endpoints, making the zero-baryon LP exact
    # when every distinct radius has a group.
    sizes = np.bincount(np.arange(len(radii))*n//len(radii))
    last = np.cumsum(1+(sizes>1).astype(int))-1
    first = np.r_[0,last[:-1]+1]
    m = last[-1]+1
    required = np.zeros(len(radii))
    np.maximum.at(required,inverse,-b)
    floor = np.sqrt(np.maximum.accumulate(required)+shift)
    b = b-shift
    den = np.sqrt(np.maximum(0.,floor[inverse]**2+b))+floor[inverse]
    correction = np.divide(b,den,out=np.zeros_like(b),where=den>0)
    coeff = p/np.sqrt(r)
    # For each sign build a lower envelope of sign * predicted LOS.
    constraints, rhs = [], []
    center = float(np.median(target))
    for sign in (1.,-1.):
        c = sign*coeff
        col = np.where(c>=0,first[group],last[group])
        matrix = np.zeros((len(target),m+2))
        coo = weights.tocoo()
        np.add.at(matrix,(coo.row,col[coo.col]),coo.data*c[coo.col])
        matrix[:,-2:] = [sign,-1.]
        constraints.append(matrix)
        rhs.append(sign*(target-center)-weights@np.minimum(c*correction,0.))
    order = np.zeros((m-1,m+2))
    j = np.arange(m-1)
    order[j,j],order[j,j+1] = 1.,-1.
    limits = np.empty(m)
    limits[first] = floor[np.cumsum(sizes)-sizes]
    limits[last] = floor[np.cumsum(sizes)-1]
    fit = linprog(np.r_[np.zeros(m+1),1.],A_ub=np.vstack([*constraints,order]),
                  b_ub=np.concatenate([*rhs,np.zeros(m-1)]),
                  bounds=[(v,None) for v in limits]+[(None,None),(0,None)],method="highs")
    if not fit.success:
        raise ValueError("Forward halo relaxation failed: "+fit.message)
    # Interior groups need not saturate the endpoints. The left endpoint
    # gives a trial profile only, checked again in the full nonlinear model.
    return float(fit.fun),n,fit.x[first[np.arange(len(radii))*n//len(radii)]]**2-shift


def independent(weights, r, p, b, target, idx):
    """Drop only inter-radius ordering. Keep one mass per distinct source radius."""
    count = int(idx.max())+1
    ref = np.full(count,np.inf)
    np.minimum.at(ref,idx,b)
    # x = sqrt(GM + min B) at each radius. The residual correction
    # sqrt(x^2 + B - min B) - x is nonnegative and maximal at the floor.
    # The LP is exact when B is constant around each ring.
    floor = np.sqrt(np.maximum(0.,ref))
    delta = b-ref[idx]
    den = np.sqrt(floor[idx]**2+delta)+floor[idx]
    correction = np.divide(delta,den,out=np.zeros_like(b),where=den>0)
    coeff = p/np.sqrt(r)
    design = weights@csr_matrix((coeff,(np.arange(len(r)),idx)),shape=(len(r),count))
    rows, rhs = [], []
    center = float(np.median(target))
    for sign in (1.,-1.):
        rows.append(hstack([sign*design,np.tile([sign,-1.],(len(target),1))]))
        rhs.append(sign*(target-center)-weights@np.minimum(sign*coeff*correction,0.))
    fit = linprog(np.r_[np.zeros(count+1),1.],A_ub=vstack(rows,format="csr"),
                  b_ub=np.concatenate(rhs),
                  bounds=[(v,None) for v in floor]+[(None,None),(0,None)],method="highs")
    if not fit.success:
        raise ValueError("Independent halo relaxation failed: "+fit.message)
    return float(fit.fun),fit.x[:count]**2-ref


def bracket(weights, xy, baryons, intrinsic, target, *, bins=128, geometry=None):
    """Intrinsic velocities seed a feasible example only. The lower bound uses beam targets."""
    if (weights.shape!=(len(target),len(xy)) or xy.shape!=(len(baryons),2)
            or intrinsic.shape!=baryons.shape or target.ndim!=1 or bins<1
            or not np.all(np.isfinite(weights.data)&(weights.data>=0))
            or not np.allclose(np.asarray(weights.sum(axis=1)).ravel(),1.,rtol=0,atol=1.e-12)):
        raise ValueError("Inconsistent flux-normalized apertures")
    if not len(target):
        return dict(status="no_complete_ring")
    weights = weights.tocsr(copy=True)
    weights.eliminate_zeros()
    use = np.unique(weights.indices)
    if not all(np.isfinite(a).all() for a in (target,xy[use],baryons[use],intrinsic[use])):
        return dict(status="unsupported")
    if geometry is None:
        radius = np.linalg.norm(xy[use],axis=1)*KPC_PER_ARCSEC
        projection = np.divide(np.sin(np.deg2rad(62))*xy[use,0]*KPC_PER_ARCSEC,
                               radius, out=np.zeros_like(radius), where=radius>0)
    else:
        # Explicit ring coordinates keep a common mass around a sampled ring.
        # Recomputing radii by hypot can split a ring by a few ulps.
        radii_kpc, projection_all = map(np.asarray, geometry)
        if radii_kpc.shape != baryons.shape or projection_all.shape != baryons.shape:
            raise ValueError("Inconsistent radius or projection")
        radius, projection = radii_kpc[use], projection_all[use]
        if (not np.isfinite([radius, projection]).all() or np.any(radius<0)
                or np.any(abs(projection)>1) or np.any(projection[radius==0]!=0)):
            raise ValueError("Invalid radius or projection")
    # The model assigns zero streaming velocity to the exact origin.
    keep = radius>0
    r, use = radius[keep],use[keep]
    if not len(r):
        return dict(status="center_only")
    w = weights[:,use]
    p = projection[keep]
    b = baryons[use]*r**2*M_PER_KPC/1.e6
    lower,n,ordered_seed = envelope(w,r,p,b,target,bins=bins)
    shift = float(np.median(b))
    if shift>0:
        shifted_lower,_,shifted_seed = envelope(w,r,p,b,target,bins=bins,shift=shift)
        lower = max(lower,shifted_lower)
    # Obtain one admissible spherical mass profile from the cold source
    # predictions. Fit only a common zero point after beam convolution.
    radii, idx = np.unique(r,return_inverse=True)
    leverage = np.asarray(w.sum(axis=0)).ravel()*p**2
    den = np.bincount(idx,weights=leverage)
    v = np.divide(intrinsic[use],p,out=np.zeros_like(p),where=abs(p)>1.e-12)
    numer = np.bincount(idx,weights=leverage*(r*v**2-b))
    valid = den>0
    seed = np.zeros(len(radii))
    seed[valid] = numer[valid]/den[valid]
    ordered = seed.copy()
    if valid.any():
        ordered[valid] = isotonic_regression(seed[valid],weights=den[valid]).x
    free_lower,free_seed = independent(w,r,p,b,target,idx)

    def feasible(trial, enforce_order):
        mass = np.maximum(trial,0.)
        np.maximum.at(mass,idx,-b)
        if enforce_order:
            mass = np.maximum.accumulate(mass)
        predicted = w@(p*np.sqrt(np.maximum(0.,mass[idx]+b)/r))
        residual = target-predicted
        vsys = .5*(residual.min()+residual.max())
        return float(np.max(abs(residual-vsys))),float(vsys)

    full = min(feasible(m,True) for m in (ordered,ordered_seed,free_seed))
    if shift>0:
        full = min(full,feasible(shifted_seed,True))
    free = min(full,feasible(seed,False),feasible(free_seed,False))
    # Every ordered witness is also feasible in the independent problem.
    lower = max(lower,free_lower)
    eps = 1.e-6
    if lower>full[0]+eps or free_lower>free[0]+eps:
        raise ValueError("Relaxed estimate exceeds feasible halo error")
    def interval(low,witness):
        return dict(lower_kms=max(0.,low-eps),upper_kms=witness[0],
                    feasible_vsys_kms=witness[1])
    full_bounds,free_bounds = interval(lower,full),interval(free_lower,free)
    lo = max(0.,full_bounds["lower_kms"]-free[0])
    hi = max(0.,full[0]-free_bounds["lower_kms"])
    return dict(status="bracket",**full_bounds,independent_radius_masses=free_bounds,
                ordering_cost_kms=dict(lower=lo,upper=hi,resolved_positive=bool(lo>eps)),
                lp_padding_kms=eps,radial_groups=n,distinct_radii=len(radii),
                tracer_count=len(use),apertures=len(target))
