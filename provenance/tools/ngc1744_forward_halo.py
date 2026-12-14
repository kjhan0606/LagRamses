"""Bracket cold spherical-halo mismatch after flux-weighted velocity mixing."""
import numpy as np
from scipy.optimize import isotonic_regression, linprog

from ngc1744_beam_null import KPC_PER_ARCSEC, M_PER_KPC


def envelope(weights, r, p, b, target, *, bins=128):
    """Relax sqrt(GM+B) within ordered radial groups. Return a numerical LP lower bound."""
    # B = R v_bar^2 can have either sign. For t = sqrt(GM), the correction
    # sqrt(t^2+B)-t decreases in magnitude as t increases.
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
    floor = np.sqrt(np.maximum.accumulate(required))
    correction = b / np.where((den := np.sqrt(np.maximum(0.,floor[inverse]**2+b))+floor[inverse])>0,den,1.)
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
    return float(fit.fun),n


def bracket(weights, xy, baryons, intrinsic, target, *, bins=128):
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
    radius = np.linalg.norm(xy[use],axis=1)*KPC_PER_ARCSEC
    # The model assigns zero streaming velocity to the exact origin.
    keep = radius>0
    r, use = radius[keep],use[keep]
    if not len(r):
        return dict(status="center_only")
    w = weights[:,use]
    p = np.sin(np.deg2rad(62))*xy[use,0]*KPC_PER_ARCSEC/r
    b = baryons[use]*r**2*M_PER_KPC/1.e6
    lower,n = envelope(w,r,p,b,target,bins=bins)
    # Obtain one admissible spherical mass profile from the cold source
    # predictions. Fit only a common zero point after beam convolution.
    radii, idx = np.unique(r,return_inverse=True)
    leverage = np.asarray(w.sum(axis=0)).ravel()*p**2
    den = np.bincount(idx,weights=leverage)
    v = np.divide(intrinsic[use],p,out=np.zeros_like(p),where=abs(p)>1.e-12)
    numer = np.bincount(idx,weights=leverage*(r*v**2-b))
    valid = den>0
    mass = np.zeros(len(radii))
    if valid.any():
        mass[valid] = isotonic_regression(numer[valid]/den[valid],weights=den[valid]).x
    np.maximum.at(mass,idx,-b)
    mass = np.maximum.accumulate(np.maximum(mass,0.))
    predicted = w@(p*np.sqrt(np.maximum(0.,mass[idx]+b)/r))
    residual = target-predicted
    vsys = .5*(residual.min()+residual.max())
    upper = float(np.max(abs(residual-vsys)))
    if lower>upper+1.e-6:
        raise ValueError("Relaxed estimate exceeds feasible halo error")
    return dict(status="bracket",lower_kms=lower,upper_kms=upper,
                feasible_vsys_kms=float(vsys),radial_groups=n,distinct_radii=len(radii),
                tracer_count=len(use),apertures=len(target))
