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
    out["constant_shape"] = shape_floor(r,midplane,r,h[:,None],radial,restoring)
    return out


def shape_interval(r, lower, upper):
    """Necessary potential-axis ratios from nonnegative density on complete spheroids.

    With m^2=R^2+alpha*z^2 and f=Phi'(m)/m >= 0, Poisson positivity
    requires m^beta f nondecreasing, beta=(2+alpha)/max(1,alpha).
    Inputs bracket the equatorial excess acceleration, not its square.
    """
    r,lo,hi = (np.asarray(v,float) for v in (r,lower,upper))
    if (r.ndim!=1 or not len(r) or lo.shape!=r.shape or hi.shape!=r.shape
            or not np.isfinite([r,lo,hi]).all() or np.any(lo>hi)
            or r[0]<=0 or np.any(np.diff(r)<=0)):
        raise ValueError("Invalid equatorial excess intervals")
    if np.any(hi<0):
        return dict(status="negative_upper_limit")
    i,j = np.triu_indices(len(r),1)
    keep = lo[i]>0
    i,j = i[keep],j[keep]
    if np.any(hi[j]==0):
        return dict(status="vanishing_outer_force")
    if not len(i):
        return dict(status="unrestricted",q_min=0.,q_max=None)
    beta = 1+(np.log(lo[i])-np.log(hi[j]))/np.log1p((r[j]-r[i])/r[i])
    k = int(np.argmax(beta))
    b = float(beta[k])
    result = dict(beta_required=b,limiting_radii_kpc=[float(r[i[k]]),float(r[j[k]])])
    # Do not declare a violation from roundoff at a vacuum Kepler boundary.
    if b>3+1.e-10:
        return dict(result,status="no_constant_shape")
    b = min(b,3.)
    return dict(result,status="necessary_interval" if b>1 else "unrestricted",
                q_min=float(np.sqrt(max(0.,(b-1)/2))),
                q_max=float(1/np.sqrt(b-2)) if b>2 else None)


def _fixed_shape(q,r,g,R,z,x,y,matched):
    """Fit validated component samples with a common monotone m^beta f."""
    alpha = q**-2
    beta = (2+alpha)/max(1.,alpha)
    # Preserve exact ties for points constructed on the equatorial spheres.
    off = np.broadcast_to(r,R.shape) if matched and q==1 else np.hypot(R,z/q)
    m,index = np.unique(np.r_[r,off.ravel(),off.ravel()],return_inverse=True)
    c = np.r_[r,R.ravel(),alpha*z.ravel()]/m[index]**beta
    target = np.r_[g,x.ravel(),y.ravel()]
    if not np.isfinite(c).all() or np.any(c<=0):
        raise ValueError("Unresolved force coefficients")

    def witness(error):
        u = np.zeros_like(m)
        np.maximum.at(u,index,(target-error)/c)
        u = np.maximum.accumulate(u)
        if np.all(u[index]<=(target+error)/c):
            return u

    lo,hi = 0.,float(np.max(abs(target)))
    u = witness(hi)
    for _ in range(53):
        trial = (lo+hi)/2
        candidate = witness(trial)
        if candidate is None:
            lo = trial
        else:
            hi,u = trial,candidate
    error = float(np.max(abs(c*u[index]-target)))
    if not np.isfinite(error) or error>hi+1.e-12*np.max(abs(target)):
        raise ArithmeticError("Invalid spheroidal witness")
    return dict(q=q,beta=beta,min_component_error_m_s2=error,
                m_kpc=m.tolist(),equatorial_inward_m_s2=(u*m**(1-beta)).tolist())


def shape_floor(r,midplane,R,z,radial,vertical,*,matched=False):
    """Relax the joint fit by ignoring links between distinct off-plane amplitudes."""
    r,g = np.asarray(r,float),np.asarray(midplane,float)
    R,z,x,y = np.broadcast_arrays(*[np.asarray(v,float) for v in (R,z,radial,vertical)])
    if (not R.size or not np.isfinite([R,z,x,y]).all() or np.any(R<=0) or np.any(z<=0)):
        raise ValueError("Require finite positive off-plane coordinates")
    if matched and not np.allclose(np.hypot(R,z),r,rtol=2.e-15,atol=0):
        raise ValueError("Expected matched spherical radii")
    def allowed(e):
        result = shape_interval(r,g-e,g+e)
        if "q_min" not in result or np.any(x+e<0) or np.any(y+e<0):
            return None
        # q^2 = z E_R / (R E_z). If both intervals include zero,
        # zero amplitude works at any shape. Endpoints q=0,infinity
        # denote limits only.
        positive_x,positive_y = x>e,y>e
        if np.any(positive_x & (y+e==0)) or np.any(positive_y & (x+e==0)):
            return None
        a,b = positive_x,positive_y
        low = np.sqrt(np.max(z[a]*(x[a]-e)/(R[a]*(y[a]+e)),initial=0.))
        high = np.sqrt(np.min(z[b]*(x[b]+e)/(R[b]*(y[b]-e)),initial=np.inf))
        low = max(low,result["q_min"])
        high = min(high,result["q_max"] or np.inf)
        if low>high:
            return None
        return dict(q_min=float(low),q_max=float(high) if np.isfinite(high) else None)

    lo,hi = 0.,float(max(np.max(abs(v)) for v in (g,x,y)))
    if allowed(0.) is not None:
        hi = 0.
    else:
        for _ in range(50):
            trial = .5*(lo+hi)
            if allowed(trial) is None:
                lo = trial
            else:
                hi = trial
    fixed = [_fixed_shape(q,r,g,R,z,x,y,matched) for q in (.7,.85,1.,1.2)]
    best = min(row["min_component_error_m_s2"] for row in fixed)
    if best+1.e-12*max(np.max(abs(v)) for v in (g,x,y))<lo:
        raise ArithmeticError("Fixed shape violates relaxed lower bound")
    return dict(component_error_floor_m_s2=lo,feasible_relaxation_m_s2=hi,
                fixed_shapes=fixed,**allowed(hi))
