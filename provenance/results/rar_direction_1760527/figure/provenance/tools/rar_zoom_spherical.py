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
    relaxed = _relax(r,R,z,g,x,y,g,x,y)
    lo = relaxed["component_error_floor_m_s2"]
    fixed = [_fixed_shape(q,r,g,R,z,x,y,matched) for q in (.7,.85,1.,1.2)]
    best = min(row["min_component_error_m_s2"] for row in fixed)
    if best+1.e-12*max(np.max(abs(v)) for v in (g,x,y))<lo:
        raise ArithmeticError("Fixed shape violates relaxed lower bound")
    return dict(fixed_shapes=fixed,**relaxed)


def _relax(r,R,z,g,x,y,G,X,Y):
    """Lowercase and uppercase arrays give lower and upper component bounds."""
    def allowed(e):
        result = shape_interval(r,g-e,G+e)
        if "q_min" not in result or np.any(X+e<0) or np.any(Y+e<0):
            return None
        # q^2 = z E_R / (R E_z). If both intervals include zero,
        # zero amplitude works at any shape. Endpoints q=0,infinity
        # denote limits only.
        positive_x,positive_y = x>e,y>e
        if np.any(positive_x & (Y+e==0)) or np.any(positive_y & (X+e==0)):
            return None
        a,b = positive_x,positive_y
        low = np.sqrt(np.max(z[a]*(x[a]-e)/(R[a]*(Y[a]+e)),initial=0.))
        high = np.sqrt(np.min(z[b]*(X[b]+e)/(R[b]*(y[b]-e)),initial=np.inf))
        low = max(low,result["q_min"])
        high = min(high,result["q_max"] or np.inf)
        if low>high:
            return None
        return dict(q_min=float(low),q_max=float(high) if np.isfinite(high) else None)

    lo,hi = 0.,float(max(np.max(abs(v)) for v in (g,x,y,G,X,Y)))
    if allowed(0.) is not None:
        hi = 0.
    else:
        for _ in range(50):
            trial = .5*(lo+hi)
            if allowed(trial) is None:
                lo = trial
            else:
                hi = trial
    return dict(component_error_floor_m_s2=lo,feasible_relaxation_m_s2=hi,**allowed(hi))


def matched_ranges(r,heights,mid,radial,vertical):
    """Minimum extra uniform error after independent variation across grids."""
    r,h,g,x,y = [np.asarray(a,float) for a in (r,heights,mid,radial,vertical)]
    if (r.ndim!=1 or h.ndim!=1 or not r.size or not h.size or
            not all(np.isfinite(a).all() for a in (r,h,g,x,y)) or
            np.any(h<=0) or np.max(h)>=np.min(r) or np.any(np.diff(r)<=0) or
            g.ndim!=2 or not len(g) or g.shape[1]!=len(r) or
            x.shape!=(len(g),len(h),len(r)) or y.shape!=x.shape):
        raise ValueError("Invalid matched grid intervals")
    z = np.broadcast_to(h[:,None],x.shape[1:])
    R = r*np.sqrt(1-(z/r)**2)
    values = np.column_stack((g,x.reshape(len(g),-1),y.reshape(len(g),-1)))
    lower,upper = values.min(0),values.max(0)
    relaxed = _relax(r,R,z,g.min(0),x.min(0),y.min(0),g.max(0),x.max(0),y.max(0))
    scale = np.max(abs(values))
    fixed = []
    for q in (.7,.85,1.,1.2):
        alpha = q**-2
        beta = (2+alpha)/max(1.,alpha)
        off = np.broadcast_to(r,R.shape) if q==1 else np.hypot(R,z/q)
        m = np.r_[r,off.ravel(),off.ravel()]
        c = np.r_[r,R.ravel(),alpha*z.ravel()]/m**beta
        # Each earlier lower limit must fit below every later upper limit.
        # Include both orders for exact ties and the independent zero bound.
        pair = (lower[:,None]*c-c[:,None]*upper)/(c[:,None]+c)
        pair[m[:,None]>m] = -np.inf
        i,j = np.unravel_index(np.argmax(pair),pair.shape)
        error = float(pair[i,j])
        if -upper.min()>error:
            i,j = None,np.argmin(upper)
            error = float(-upper[j])
        error = max(0.,error)
        if error+1.e-12*scale<relaxed["component_error_floor_m_s2"]:
            raise ArithmeticError("Relaxation exceeds interval optimum")

        def location(k,is_lower):
            if k<len(r):
                component,a,b = "midplane",r[k],0.
            else:
                axis,index = divmod(k-len(r),R.size)
                component = ("radial","vertical")[axis]
                a,b = R.flat[index],z.flat[index]
            extremum = np.argmin if is_lower else np.argmax
            return dict(component=component,R_kpc=float(a),z_kpc=float(b),
                        m_kpc=float(m[k]),grid_index=int(extremum(values[:,k])),
                        bound_m_s2=float((lower if is_lower else upper)[k]))
        fixed.append(dict(q=q,min_extra_error_m_s2=error,
                          lower_limit=location(i,True) if error and i is not None else None,
                          upper_limit=location(j,False) if error else None))
    return dict(fixed_shapes=fixed,**relaxed)

def _crossing(r,z,xmin,xmax,ymin,ymax):
    valid = (xmin>0)&(ymin>0)
    points = []
    for j,k in zip(*np.nonzero(valid),strict=True):
        x,h = r[j,k],z[j,k]
        # Intercept extremes over independent component ranges.
        qlo = (h/x)*(xmin[j,k]/ymax[j,k])
        qhi = (h/x)*(xmax[j,k]/ymin[j,k])
        a = [x*x+h*h/qhi,x*x+h*h/qlo]
        c = [h*h+x*x*qlo,h*h+x*x*qhi]
        if not np.isfinite([a,c]).all():
            raise ValueError("Unresolved spheroid intercept")
        points.append(dict(radius_kpc=float(x),height_kpc=float(h),
                           equatorial_squared_kpc2=a,polar_squared_kpc2=c))

    def low_c(point):
        return point["polar_squared_kpc2"][0]

    # Among points certainly interior in equatorial extent, retain the
    # largest lower polar intercept. Ignore round-off near shared surfaces.
    ends = sorted(points,key=lambda p:p["equatorial_squared_kpc2"][1])
    tip = witness = None
    cursor = 0
    for outer in sorted(points,key=lambda p:p["equatorial_squared_kpc2"][0]):
        while (cursor<len(ends) and ends[cursor]["equatorial_squared_kpc2"][1]*(1+1e-12)
               < outer["equatorial_squared_kpc2"][0]):
            if tip is None or low_c(ends[cursor])>low_c(tip):
                tip = ends[cursor]
            cursor += 1
        if tip is not None and low_c(tip)>outer["polar_squared_kpc2"][1]*(1+1e-12):
            witness = [tip,outer]
            break
    return dict(usable_points=len(points),excluded_points=int(valid.size-len(points)),
                crossing_pair=witness)


def nesting_ranges(r,z,er,ez,*,margin=False):
    """Test coaxial nested spheroids on arbitrary 2-D arrays of (R,z) points."""
    r,z,er,ez = [np.asarray(a,float) for a in (r,z,er,ez)]
    if (r.ndim!=2 or z.shape!=r.shape or not r.size or er.ndim!=3
            or not len(er) or er.shape[1:]!=r.shape or ez.shape!=er.shape
            or not np.isfinite([er,ez]).all() or not np.isfinite([r,z]).all()
            or not np.all((r>0)&(z>0))):
        raise ValueError("Invalid mirrored force tables")
    xl,xu = er.min(0),er.max(0)
    yl,yu = ez.min(0),ez.max(0)

    def inspect(e):
        return _crossing(r,z,xl-e,xu+e,yl-e,yu+e)

    result = inspect(0.)
    if not margin:
        return result
    lo = hi = 0.
    pair = result["crossing_pair"]
    if pair is not None:
        # At hi no point can have both lower limits strictly positive.
        hi = float(np.minimum(xl,yl).max())
        for _ in range(48):
            trial = (lo+hi)/2
            candidate = inspect(trial)["crossing_pair"]
            if candidate is None:
                hi = trial
            else:
                pair,lo = candidate,trial
    result.update(extra_error_floor_m_s2=lo,first_unresolved_m_s2=hi,
                  limiting_crossing_pair=pair)
    return result
