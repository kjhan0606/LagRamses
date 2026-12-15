"""Radial force moments for the same gas column as the vertical virial test."""
import numpy as np

from ngc2403_external_halo import dm_v2
from ngc2403_fr02_periodic_boxes import reflect


def radial_v2(phi, r, z, cell, unit):
    """Return R dPhi/dR averaged in azimuth, plus the archived midplane median."""
    n = len(phi)
    if (phi.shape != (n,n,n) or not np.isfinite(np.r_[r,z,cell,unit]).all()
            or min(cell, unit, min(r)) <= 0 or min(z) < 0 or max(max(r),max(z)) >= (n-3)*cell):
        raise ValueError("Invalid radial column")
    az = 2*np.pi*np.arange(64)/64
    x,y = [r[:,None]*f(az)/cell-.5 for f in (np.cos,np.sin)]
    i,j = np.floor(x).astype(int), np.floor(y).astype(int)
    u = z/cell-.5
    k = np.floor(u).astype(int)
    nodes = np.arange(k.max()+2)
    force = np.zeros((*x.shape,len(nodes)))
    for a,wx in enumerate((1-(x-i),x-i)):
        for b,wy in enumerate((1-(y-j),y-j)):
            for dx,dy,proj in ((1,0,np.cos(az)),(0,1,np.sin(az))):
                def value(step):
                    return phi[reflect(i+a+step*dx,n)[:,:,None],reflect(j+b+step*dy,n)[:,:,None],nodes]
                grad = 8*(value(1)-value(-1))-(value(2)-value(-2))
                force += (proj*wx*wy)[:,:,None]*grad
    force *= r[:,None,None]*unit**2/(12*cell)
    mean = force.mean(axis=1)
    samples = mean[:,reflect(k,n)]*(1-(u-k))+mean[:,k+1]*(u-k)
    return np.median(force[:,:,0],axis=1), mean[:,0], samples


def halo_v2(r,z,halo):
    s = np.hypot(r[:,None],z)
    return dm_v2(s,halo["dmo_m200c_msun"],halo["r200c_kpc"],halo["c200c"])*(r[:,None]/s)**2


def speeds(fields,z,weights,h):
    median,mean,samples = fields
    w = weights/z
    result = dict(midplane_median=median,midplane_mean=mean)
    for limit in (12,16):
        keep = z < limit*h
        np.testing.assert_allclose(w[keep].sum(),-np.expm1(-limit),rtol=1.e-10)
        result[f"column_{limit}h"] = np.average(samples[:,keep],axis=1,weights=w[keep])
    if not np.isfinite(list(result.values())).all() or np.min(list(result.values())) <= 0:
        raise ValueError("Nonpositive integrated radial force")
    return {name:np.sqrt(v2) for name,v2 in result.items()}


def distances(v,obs):
    gap = 2*np.log10(np.asarray(obs["speed_kms"])/v)
    out = {}
    for label,cov in obs["cov_dex2"].items():
        a = np.linalg.solve(cov,np.ones_like(v))
        d = gap-(a@gap)/a.sum()
        out[label] = float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(cov),d)))
    return out


def compare(fields,r,z,weights,h,anchors,archive,obs):
    baryon,qumond = fields
    models = {"qumond":speeds(qumond,z,weights,h)}
    for name,group in anchors.items():
        halo, = [c for c in group if c["stellar_offset_dex"] == c["concentration_offset_dex"] == 0]
        dm = halo_v2(r,np.r_[0.,z],halo)
        models[name] = speeds((baryon[0]+dm[:,0],baryon[1]+dm[:,0],baryon[2]+dm[:,1:]),z,weights,h)
    result = {}
    for name,variants in models.items():
        result[name] = {}
        for variant,v in variants.items():
            score = {key:distances(v,obs[key]) for key in ("circular","rotation_fixed_cov")}
            if variant == "midplane_median":
                for key,rows in score.items():
                    for label,d in rows.items():
                        for anchor in (anchors if name=="qumond" else [name]):
                            ref = archive["scores"][key][anchor][label]["free_scale"]
                            target = ref["qumond" if name=="qumond" else "nominal_nfw"]
                            np.testing.assert_allclose(d,target,rtol=1.e-8,atol=1.e-9)
            result[name][variant] = dict(speed_kms=v.tolist(),shape_distance=score)
    return result


def shape_slope(q,n,cov):
    x = 2*np.log10(q/n)
    a = np.linalg.solve(cov,np.ones_like(x))
    return 2*np.linalg.solve(cov,x-(a@x)/a.sum())


def pressure_path(q, n, vr, vc, cov):
    """D_NFW^2 - D_Q^2 along a linear interpolation in squared speed."""
    q,n,vr,vc,cov = (np.asarray(a,float) for a in (q,n,vr,vc,cov))
    if (q.ndim != 1 or len(q)<2 or not q.shape == n.shape == vr.shape == vc.shape
            or not np.isfinite([q,n,vr,vc]).all() or np.min([q,n,vr,vc])<=0
            or cov.shape != (len(q),len(q)) or not np.isfinite(cov).all()
            or not np.allclose(cov,cov.T,rtol=1.e-12,atol=0)):
        raise ValueError("Invalid pressure path")
    np.linalg.cholesky(cov)
    # P is the precision after removing a common shift in log acceleration.
    # The quadratic data terms cancel, leaving a fixed slope 2 P (q_log - n_log).
    slope = shape_slope(q,n,cov)
    start = slope @ (np.log10(vr/q)+np.log10(vr/n))
    ratio = (vc/vr)**2-1
    def change(t):
        return slope*np.log1p(t*ratio)/np.log(10)
    end = start+change(1.).sum()
    # Remove the uniform speed rescaling before attributing the change to rings.
    shift = 2*np.log10(vc/vr)
    terms = slope*(shift-shift.mean())
    np.testing.assert_allclose(terms.sum(),end-start,atol=1.e-10,rtol=1.e-10)
    # Each term in the derivative has extrema at the two endpoints.
    deriv = slope*ratio/np.log(10)
    tol = 1.e-10*max(1.,abs(start),abs(end),abs(deriv).sum())
    # Subdivide if terms with opposite signs give loose bounds over [0,1].
    for parts in (1,8,64,512):
        grid = np.linspace(0.,1.,parts+1)[:,None]
        values = deriv/(1+grid*ratio)
        low = np.minimum(values[:-1],values[1:]).sum(axis=1).min()
        high = np.maximum(values[:-1],values[1:]).sum(axis=1).max()
        monotone = low>tol or high < -tol
        if monotone or values.sum(axis=1).min() <= 0 <= values.sum(axis=1).max():
            break
    crossing = None
    if min(abs(start),abs(end))<=tol:
        status = "endpoint_near_tie"
    elif not monotone:
        status = "unresolved"
    elif np.sign(start)==np.sign(end):
        status = "no_crossing"
    else:
        status = "unique_crossing"
        left,right = 0.,1.
        for _ in range(48):
            mid = (left+right)/2
            if np.sign(start+change(mid).sum()) == np.sign(start):
                left = mid
            else:
                right = mid
        crossing = (left+right)/2
    return dict(rotation_gap2=float(start),circular_gap2=float(end),
                centered_ring_terms=terms.tolist(),derivative_bounds=[float(low),float(high)],
                status=status,pressure_fraction=crossing)


def influence(r,models,obs):
    """One deletion at a time with a new free scale and marginal covariance."""
    before,after = obs["rotation_fixed_cov"],obs["circular"]
    vr,vc = [np.asarray(row["speed_kms"]) for row in (before,after)]
    if len(r)!=7 or vr.shape!=(7,) or vc.shape!=(7,) or before["cov_dex2"]!=after["cov_dex2"]:
        raise ValueError("Expected seven rings with identical fixed covariance")
    rows = []
    for anchor,variants in models.items():
        if anchor=="qumond":
            continue
        for variant,nfw in variants.items():
            qumond = models["qumond"][variant]
            q,n = [np.asarray(row["speed_kms"]) for row in (qumond,nfw)]
            for label,cov in after["cov_dex2"].items():
                c = np.asarray(cov)
                full = pressure_path(q,n,vr,vc,c)
                for key,field in (("rotation_fixed_cov","rotation_gap2"),("circular","circular_gap2")):
                    dn,dq = [row["shape_distance"][key][label] for row in (nfw,qumond)]
                    np.testing.assert_allclose(full[field],dn**2-dq**2,rtol=1.e-9,atol=1.e-10)
                deletions = []
                for i,radius in enumerate(r):
                    keep = np.arange(len(r))!=i
                    sub = pressure_path(q[keep],n[keep],vr[keep],vc[keep],c[np.ix_(keep,keep)])
                    deletions.append(dict(omitted_kpc=float(radius),**sub))
                rows.append(dict(anchor=anchor,variant=variant,covariance=label,
                                 full=full,leave_one_out=deletions))
    return rows


def spherical_column(r,z,weights,radial_excess,restoring_excess):
    """Sharp single-column bounds for nonnegative, nonincreasing spherical halo density."""
    r,z,weights,fr,fz = (np.asarray(x,float) for x in (r,z,weights,radial_excess,restoring_excess))
    if (r.ndim!=1 or z.ndim!=1 or not r.size or not z.size or weights.shape!=z.shape
            or fr.shape!=fz.shape or fr.shape!=(len(r),len(z))
            or not all(np.isfinite(x).all() for x in (r,z,weights,fr,fz))
            or min(r)<=0 or min(z)<=0 or min(weights)<=0):
        raise ValueError("Invalid column samples")
    measure = weights/z
    g = np.average(fr,axis=1,weights=measure)
    d = fz@weights
    point = measure/np.hypot(r[:,None],z)**3
    # D is truncated without renormalizing, G uses a normalized column average.
    lower = measure.sum()*(point@z**2)/point.sum(axis=1)/r**2
    upper = (measure@z**2)/r**2
    if np.any(lower>upper*(1+1.e-12)):
        raise ArithmeticError("Inverted spherical column interval")
    # The error square intersects G>=0 and lower*G<=D<=upper*G at this radius.
    error = np.maximum.reduce([np.zeros_like(g),-g,-d,(lower*g-d)/(1+lower),(d-upper*g)/(1+upper)])
    witness_g = np.maximum.reduce([np.zeros_like(g),g-error,(d-error)/upper])
    witness_d = np.maximum(lower*witness_g,d-error)
    scale = np.maximum(abs(g),abs(d))
    if (np.any(witness_g>g+error+1.e-12*scale) or np.any(witness_d>d+error+1.e-12*scale)
            or np.any(witness_d>upper*witness_g+1.e-12*scale)):
        raise ArithmeticError("Infeasible column witness")
    return dict(radial_excess_v2=g.tolist(),vertical_excess_v2=d.tolist(),
                ratio_lower=lower.tolist(),ratio_upper=upper.tolist(),
                minimum_common_error_v2=error.tolist(),witness_radial_v2=witness_g.tolist(),
                witness_vertical_v2=witness_d.tolist())


def dispersion_range(column,baryon_v2):
    """Required total dispersion when the spherical halo matches the radial column exactly."""
    rows = []
    for g,d,lo,hi,b in zip(column["radial_excess_v2"],column["vertical_excess_v2"],
                           column["ratio_lower"],column["ratio_upper"],baryon_v2,strict=True):
        if not np.isfinite(b) or min(b,b+d)<0:
            raise ValueError("Invalid vertical support")
        if g<0:
            rows.append(None)
            continue
        low,high,target = np.sqrt([b+lo*g,b+hi*g,b+d])
        rows.append(dict(allowed_kms=[float(low),float(high)],qumond_kms=float(target),
                         signed_distance_kms=float(target-np.clip(target,low,high))))
    return rows


def sphere_basis(r,z,weights):
    """Column response to uniform balls ending at each distinct sampled spherical radius."""
    r,z,weights = map(lambda x:np.asarray(x,float),(r,z,weights))
    if (any(x.ndim!=1 or not x.size or not np.isfinite(x).all() or min(x)<=0 for x in (r,z,weights))
            or weights.shape!=z.shape or np.any(np.diff(z)<=0) or np.any(np.diff(r)<=0)):
        raise ValueError("Invalid spherical column grid")
    s = np.hypot(r[:,None],z)
    edges = np.unique(s)
    measure = weights/z
    basis = np.empty((2,len(r),len(edges)))
    for i,si in enumerate(s):
        # Inside a ball F=1 and outside F=(edge/s)^3. Sum both pieces in O(n log n).
        count = np.searchsorted(si,edges,side="right")
        for j,w in enumerate((measure*r[i]**2/measure.sum(),weights*z)):
            inside = np.r_[0.,np.cumsum(w)]
            outside = np.r_[np.cumsum((w/si**3)[::-1])[::-1],0.]
            basis[j,i] = inside[count]+edges**3*outside[count]
    return edges,basis.reshape(2*len(r),-1)


def sphere_distance(edges,basis,target,ceiling=None):
    """Numerically bracket the closest nonnegative mixture in maximum absolute error."""
    from scipy.optimize import linprog

    ceiling = target if ceiling is None else ceiling
    if (target.shape!=ceiling.shape or not np.isfinite([target,ceiling]).all() or np.any(target>ceiling)):
        raise ValueError("Invalid moment intervals")
    scale = max(1.,float(np.max(np.abs([target,ceiling]))))
    norm = basis.max(axis=0)
    matrix = basis/norm
    both = np.vstack((matrix,-matrix))
    fit = linprog(np.r_[np.zeros(len(edges)),1.],A_ub=np.column_stack((both,-np.ones(len(both)))),
                  b_ub=np.r_[ceiling,-target]/scale,method="highs",
                  options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not fit.success:
        raise ArithmeticError(fit.message)
    coeff = np.maximum(0.,fit.x[:-1])*scale/norm
    used = coeff>0
    prediction = basis[:,used]@coeff[used]
    nearest = np.clip(prediction,target,ceiling)
    upper = float(np.max(abs(prediction-nearest)))
    # For any p with p A <= 0 and ||p||_1 <= 1, p y is a lower bound.
    left,right = np.split(fit.ineqlin.marginals,2)
    p = left-right
    # Each normalized column sums to at least one. Repair positive roundoff
    # in the dual constraints by a common shift before normalization.
    p -= max(0.,float(np.max(p@matrix)))+1.e-13
    p /= max(1.,float(abs(p).sum()))
    # The worst allowed target for the dual depends on the sign of each weight.
    worst = np.where(p>=0,target,ceiling)
    if p@worst<=0:
        p.fill(0.)
    lower = float(p@worst)
    if np.max(p@matrix)>1.e-14 or lower>upper+1.e-10*scale:
        raise ArithmeticError("Inconsistent spherical halo bounds")
    return dict(lower_v2=lower,upper_v2=upper,dual_weights=p.tolist(),
                ball_radii_kpc=edges[used].tolist(),ball_force_per_radius_v2_kpc2=coeff[used].tolist(),
                predicted_v2=prediction.tolist(),nearest_target_v2=nearest.tolist())


def joint_sphere(r,z,weights,column):
    edges,basis = sphere_basis(r,z,weights)
    g,d = (np.asarray(column[key],float) for key in ("radial_excess_v2","vertical_excess_v2"))
    if g.shape!=(len(r),) or d.shape!=g.shape or not np.isfinite([g,d]).all():
        raise ValueError("Invalid target moments")
    radial = sphere_distance(edges,basis[:len(r)],g)
    joint = sphere_distance(edges,basis,np.r_[g,d])
    local = max(column["minimum_common_error_v2"])
    tol = 1.e-10*max(1.,np.max(abs(g)),np.max(abs(d)))
    if joint["upper_v2"]+tol<max(local,radial["lower_v2"]):
        raise ArithmeticError("Joint fit violates a relaxed bound")
    return dict(radial_only=radial,joint=joint,
                additional_error_lower_v2=max(0.,joint["lower_v2"]-radial["upper_v2"]),
                additional_error_upper_v2=max(0.,joint["upper_v2"]-radial["lower_v2"]))


def grid_sphere(r,z,weights,columns):
    """Lower bound the extra vertical mismatch for every target in the sampled grid ranges."""
    from itertools import product

    edges,a = sphere_basis(r,z,weights)
    n = len(r)
    values = np.array([np.r_[row["radial_excess_v2"],row["vertical_excess_v2"]] for row in columns],float)
    if not 1<=n<=7 or values.shape!=(len(columns),2*n) or not np.isfinite(values).all():
        raise ValueError("Expected one to seven matched columns")
    lo,hi = values.min(axis=0),values.max(axis=0)
    joint = sphere_distance(edges,a,lo,hi)
    p = np.asarray(joint["dual_weights"])
    # For every target y, joint(y) >= p.y. Subtracting the convex radial
    # distance leaves a concave lower bound, minimized at a box vertex.
    vertical_min = p[n:]@np.where(p[n:]>=0,lo[n:],hi[n:])
    gaps = []
    worst = None
    for vertex in product(*(np.unique([l,h]) for l,h in zip(lo[:n],hi[:n],strict=True))):
        g = np.asarray(vertex)
        radial = sphere_distance(edges,a[:n],g)
        floor = float(p[:n]@g+vertical_min-radial["upper_v2"])
        if not gaps or floor<min(gaps):
            worst = radial
        gaps.append(floor)
    # A common target gives an attainable upper estimate on the minimum increase.
    trial = np.array(joint["nearest_target_v2"])
    same = sphere_distance(edges,a[:n],trial[:n])
    lower = max(0.,min(gaps))
    upper = max(0.,joint["upper_v2"]-same["lower_v2"])
    if lower>upper+1.e-9*max(1.,np.max(abs(values))):
        raise ArithmeticError("Inconsistent vertical penalty over grids")
    return dict(minimum_v2=lo.tolist(),maximum_v2=hi.tolist(),joint_box=joint,
                radial_vertex_count=len(gaps),limiting_radial_fit=worst,radial_at_trial=same,
                minimum_additional_error_lower_v2=lower,minimum_additional_error_upper_v2=upper)


def common_drift(offset,change):
    """Maximize the worst signed squared-distance gap under one bounded profile."""
    from scipy.optimize import linprog
    b,m = np.asarray(offset,float),np.asarray(change,float)
    if (b.ndim!=1 or m.ndim!=2 or len(b)!=len(m) or not b.size or not m.shape[1]
            or not np.isfinite(b).all() or not np.isfinite(m).all()):
        raise ValueError("Invalid common drift constraints")
    # b + m x >= t for every grid and covariance. Each x is a log shift fraction.
    k = m.shape[1]
    fit = linprog(np.r_[np.zeros(k),-1.], A_ub=np.column_stack((-m,np.ones(len(b)))),
                  b_ub=b,bounds=[(0.,1.)]*k+[(None,None)],method="highs",
                  options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not fit.success:
        raise ValueError(f"Drift optimization failed: {fit.message}")
    x = np.clip(fit.x[:k],0.,1.)
    signed = b+m@x
    # Any convex combination of the rows bounds their minimum from above.
    weights = np.maximum(-fit.ineqlin.marginals,0.)
    weights /= weights.sum()
    upper = float(weights@b+np.maximum(weights@m,0.).sum())
    lower = float(signed.min())
    tol = 1.e-8*max(1.,float(np.max(abs(b)+abs(m).sum(axis=1))))
    if not np.isfinite([upper,lower]).all() or abs(upper-lower)>tol:
        raise ValueError("Common drift bounds do not agree")
    status = "attainable" if lower>tol else "excluded" if upper < -tol else "unresolved"
    return dict(status=status,minimum_gap=lower,upper_bound=upper,tolerance=tol,
                fractions=x.tolist(),signed_gaps=signed.tolist(),dual_weights=weights.tolist())


def shared_log_interval(start, end, tol):
    """Intersection of strict positive-margin regions on a common log-speed path."""
    a,b = np.asarray(start,float),np.asarray(end,float)
    if (a.ndim!=1 or not a.size or a.shape!=b.shape or not np.isfinite([a,b]).all()
            or not 0<=tol<np.inf):
        raise ValueError("Invalid pressure endpoints")
    if np.any(np.maximum(a,b)<=tol):
        return None
    # For any row needing a cut, exactly one endpoint exceeds the margin.
    lower,upper = np.flatnonzero(a<=tol),np.flatnonzero(b<=tol)
    lo,hi = 0.,1.
    left = right = None
    for indices,increasing in ((lower,True),(upper,False)):
        if indices.size:
            cuts = (tol-a[indices])/(b[indices]-a[indices])
            if increasing:
                j = np.argmax(cuts)
                lo,left = float(cuts[j]),int(indices[j])
            else:
                j = np.argmin(cuts)
                hi,right = float(cuts[j]),int(indices[j])
    if lo>=hi:
        return None
    return dict(bounds=[lo,hi],included=[left is None,right is None],
                limiting_rows=[left,right])


def mixture_windows(tags, components, weights, obs, qs, ns):
    """Bracket common log-pressure fractions valid across all grids and covariance mixtures."""
    from ddo154_mixture import grid_curves, subdivide
    labels = list(obs["circular"]["cov_dex2"])
    if len(labels)!=2:
        raise ValueError("Expected two covariance endpoints")
    cov = [obs["circular"]["cov_dex2"][k] for k in labels]
    for label,c in zip(labels,cov):
        np.testing.assert_array_equal(obs["rotation_fixed_cov"]["cov_dex2"][label],c)
    vr,vc = (obs[k]["speed_kms"] for k in ("rotation_fixed_cov","circular"))
    grids = sorted({(box,mesh) for box,mesh,_ in tags})
    lookup = {tuple(tag):i for i,tag in enumerate(tags)}
    if len(grids)!=4 or set(lookup)!={(b,m,k) for b,m in grids for k in labels}:
        raise ValueError("Missing paired covariance endpoints")
    curves = []
    for box,mesh in grids:
        i,j = (lookup[box,mesh,k] for k in labels)
        for speeds in (qs,ns):
            np.testing.assert_array_equal(speeds[i],speeds[j])
        grid = grid_curves(weights,cov,vr,vc,qs[i],ns[i])
        # Covariance zero has unit determinant ratio. At endpoint one the
        # positive determinant rescales the gap, preserving the tie fraction.
        for name,rows in (("shape",np.diff(np.eye(7),axis=0)),("bends",np.asarray(weights))):
            det = [np.linalg.det(rows @ np.asarray(c) @ rows.T) for c in cov]
            for idx,end in ((i,0),(j,-1)):
                expected = [sum(part[k] for key,part in components[idx].items()
                                if name=="shape" or key=="bends") for k in ("rotation_gap2","circular_gap2")]
                np.testing.assert_allclose(grid[name][end]*det[0]/det[end],expected,rtol=1.e-8,atol=1.e-9)
        curves.append(grid)
    tol = 1.e-10
    result = dict(grids=grids,covariance_endpoints=labels,numerator_tolerance=tol)
    for metric in curves[0]:
        # The bend numerator is linear in mixture weight. No subdivision
        # is needed. For higher degrees, endpoints alone give an outer bound.
        depth = 0 if metric=="bends" else 6
        coeff = np.stack([grid[metric] for grid in curves])
        parts = subdivide(coeff,depth)
        out = dict(degree=coeff.shape[1]-1,segments=2**depth,coefficients=coeff.tolist())
        if metric=="bends":
            # An endpoint tie is not a strict reversal. Near-zero cases
            # remain visible in coefficients even when no crossing is reported.
            out["endpoint_crossings"] = [[float(a/(a-b)) if min(a,b)<-tol and max(a,b)>tol
                                          else None for a,b in row] for row in coeff]
        for sign,model in ((1,"qumond"),(-1,"nfw")):
            def region(values):
                a,b = (sign*values.reshape(-1,2)).T
                interval = shared_log_interval(a,b,tol)
                if interval is not None:
                    interval["limiting_rows"] = [None if k is None else
                        list(map(int,np.unravel_index(k,values.shape[:-1]))) for k in interval["limiting_rows"]]
                return interval
            out[model] = dict(sufficient=region(parts),necessary=region(parts[:,:,[0,-1],:]))
        result[metric] = out
    return result


def pressure_windows(r, base, terms, vr, vc, qs, ns, labels, covariance):
    """Restore rotation speeds on each contiguous interval without removing data."""
    r = np.asarray(r, float)
    if r.shape != (7,) or not np.isfinite(r).all() or not np.all(np.diff(r)>0):
        raise ValueError("Expected seven ordered radii")
    m = np.asarray(terms)
    corrected = np.asarray(base) + m.sum(axis=1)
    tol = 1.e-9 * max(1., float(np.max(abs(base) + abs(m).sum(axis=1))))
    def ordering(g):
        if np.all(g > tol):
            return "qumond"
        if np.all(g < -tol):
            return "nfw"
        return "mixed_or_tied"
    initial = ordering(corrected)
    windows = []
    for width in range(1,8):
        for start in range(8-width):
            stop = start + width
            v = vc.copy()
            v[start:stop] = vr[start:stop]
            gap = corrected - m[:,start:stop].sum(axis=1)
            direct = []
            for q,n,label in zip(qs,ns,labels,strict=True):
                data = dict(speed_kms=v,cov_dex2={label:covariance[label]})
                direct.append(distances(n,data)[label]**2 - distances(q,data)[label]**2)
            np.testing.assert_allclose(gap,direct,rtol=1.e-9,atol=1.e-9)
            ranges = {}
            for model,sign in (("qumond",1),("nfw",-1)):
                region = shared_log_interval(sign*corrected,sign*gap,tol)
                ranges[model] = region
                if region is None:
                    continue
                lo,hi = region["bounds"]
                t = (lo+hi)/2
                trial = vc*(v/vc)**t
                data = dict(speed_kms=trial,cov_dex2=covariance)
                check = np.array([distances(n,data)[label]**2-distances(q,data)[label]**2
                                  for q,n,label in zip(qs,ns,labels,strict=True)])
                np.testing.assert_allclose(check,(1-t)*corrected+t*gap,rtol=1.e-9,atol=1.e-9)
                if ordering(check)!=model:
                    raise ArithmeticError("Unresolved pressure interval midpoint")
                region["peak_speed_change_at_bounds_kms"] = [
                    float(np.max(abs(vc*((v/vc)**f-1)))) for f in (lo,hi)]
            windows.append(dict(log_restoration=ranges,first_kpc=float(r[start]),last_kpc=float(r[stop-1]),
                                count=width,gap2=gap.tolist(),ordering=ordering(gap)))
    opposite = {"nfw":"qumond","qumond":"nfw"}.get(initial)
    shortest = next((w["count"] for w in windows if w["ordering"]==opposite),None)
    return dict(corrected_ordering=initial,tolerance=tol,minimum_reversal_count=shortest,
                windows=windows)


def joint_pressure(group,obs,r,weights):
    """A single interpolation of log squared speeds for all grids and error choices."""
    vr,vc = (np.asarray(obs[key]["speed_kms"]) for key in ("rotation_fixed_cov","circular"))
    if len(group)!=4 or vr.shape!=(7,) or vc.shape!=(7,) or np.min([vr,vc])<=0:
        raise ValueError("Expected four grids and seven positive rings")
    shift = 2*np.log10(vc/vr)
    groups = {}
    for row in group:
        for item in row["pressure_paths"]:
            anchor,variant,label = (item[k] for k in ("anchor","variant","covariance"))
            q,n = (np.asarray(row["radial"][model][variant]["speed_kms"]) for model in ("qumond",anchor))
            cov = np.asarray(obs["circular"]["cov_dex2"][label])
            slope = shape_slope(q,n,cov)
            terms = slope*shift
            base = item["full"]["rotation_gap2"]
            np.testing.assert_allclose(base+terms.sum(),item["full"]["circular_gap2"],atol=1.e-9,rtol=1.e-9)
            key = (anchor,variant)
            tag = [row["box_kpc"],row["mesh"],label]
            groups.setdefault(key,[]).append((tag,base,terms,q,n,label))
    report = []
    for (anchor,variant),rows in groups.items():
        tags,b,m,qs,ns,labels = zip(*rows)
        if len(set(map(tuple,tags)))!=8 or len(rows)!=8:
            raise ValueError("Missing or duplicate pressure comparison")
        record = dict(height_kpc=group[0]["height_kpc"],anchor=anchor,variant=variant,
                      grid_covariance=tags,rotation_gap2=b,change_by_ring=np.asarray(m).tolist())
        components = [shape_components(r,weights,obs["circular"]["cov_dex2"][label],q,n,vr,vc)
                      for q,n,label in zip(qs,ns,labels)]
        record["components"] = components
        record["covariance_mixture"] = mixture_windows(tags,components,weights,obs,qs,ns)
        record["restore_rotation"] = pressure_windows(
            r,np.asarray(b),m,vr,vc,qs,ns,labels,obs["circular"]["cov_dex2"])
        for name,expected in (("rotation_gap2",b),("change_by_ring",m)):
            recovered = [np.sum([part[name] for part in row.values()],axis=0) for row in components]
            np.testing.assert_allclose(recovered,expected,atol=1.e-9,rtol=1.e-9)
        for sign,model in ((1,"qumond"),(-1,"nfw")):
            result = common_drift(sign*np.asarray(b),sign*np.asarray(m))
            v = vr*(vc/vr)**np.asarray(result["fractions"])
            data = dict(speed_kms=v,cov_dex2=obs["circular"]["cov_dex2"])
            check = [sign*(distances(n,data)[label]**2-distances(q,data)[label]**2)
                     for q,n,label in zip(qs,ns,labels)]
            np.testing.assert_allclose(check,result["signed_gaps"],atol=1.e-9,rtol=1.e-9)
            split = [{key:float(part["rotation_gap2"]+np.dot(part["change_by_ring"],result["fractions"]))
                      for key,part in row.items()} for row in components]
            np.testing.assert_allclose([sum(row.values()) for row in split],sign*np.asarray(check),
                                       atol=1.e-9,rtol=1.e-9)
            record[model] = dict(speed_kms=v.tolist(),components_nfw_minus_qumond=split,**result)
        report.append(record)
    return report


def archived_pressure(r,profile,anchors,grids):
    """Replay only the midplane profiles of Grammar 1749741."""
    obs = profile["observations"]
    idx = profile["scored_indices"]
    report = dict(radii_kpc=r.tolist(),settings=[],joint_pressure=[],source_job=1749741)
    for h in (.2,.65):
        group = []
        for box,mesh in grids:
            old, = [s for s in profile["settings"] if (s["height_kpc"],s["box_kpc"],s["mesh"])==(h,box,mesh)]
            b,q = [np.asarray(old[name])[idx] for name in ("baryon_kms","qumond_kms")]
            speeds_by_model = {"qumond":q}
            for name,cases in anchors.items():
                halo, = [c for c in cases if c["stellar_offset_dex"]==c["concentration_offset_dex"]==0]
                speeds_by_model[name] = np.sqrt(b*b+halo_v2(r,np.array([0.]),halo)[:,0])
            models = {}
            for model,v in speeds_by_model.items():
                scores = {key:distances(v,obs[key]) for key in ("rotation_fixed_cov","circular")}
                for key,variants in scores.items():
                    for label,value in variants.items():
                        w = np.asarray(profile["weights"],float)
                        residual = w @ (2*np.log10(np.asarray(obs[key]["speed_kms"])/v))
                        c = w @ np.asarray(obs[key]["cov_dex2"][label]) @ w.T
                        bend = np.sqrt(residual @ np.linalg.solve(c,residual))
                        for anchor in (anchors if model=="qumond" else [model]):
                            expected = old["scores"][key][anchor][label]
                            metric = "qumond" if model=="qumond" else "nominal_nfw"
                            np.testing.assert_allclose([value,bend],
                                [expected["free_scale"][metric],expected["bends"][metric]],rtol=1.e-8,atol=1.e-9)
                models[model] = dict(midplane_median=dict(speed_kms=v.tolist(),shape_distance=scores))
            group.append(dict(height_kpc=h,box_kpc=box,mesh=mesh,radial=models,
                              pressure_paths=influence(r,models,obs)))
        report["settings"].extend(group)
        report["joint_pressure"].extend(joint_pressure(group,obs,r,profile["weights"]))
    return report


def shape_components(r,weights,cov,q,n,vr,vc):
    """Orthogonal contributions to the signed shape gap and its pressure response."""
    r,w,c,q,n,vr,vc = (np.asarray(x,float) for x in (r,weights,cov,q,n,vr,vc))
    if (r.shape!=(7,) or w.shape!=(2,7) or c.shape!=(7,7) or np.any(np.diff(r)<=0)
            or not np.isfinite([r,q,n,vr,vc]).all() or np.min([r,q,n,vr,vc])<=0
            or not np.isfinite(w).all() or not np.isfinite(c).all()):
        raise ValueError("Invalid ring components")
    x = np.log10(r)
    x = (x-x.mean())/x.std()
    poly = np.column_stack((np.ones(7),x,x*x))
    np.testing.assert_allclose(w@poly,0.,atol=1.e-11)
    np.testing.assert_allclose(c,c.T,atol=0.,rtol=1.e-12)
    chol = np.linalg.cholesky(c)
    whiten = np.linalg.solve(chol,np.eye(7))
    # W annihilates quadratics, so W L is orthogonal to L^-1 poly.
    basis = np.column_stack((whiten@poly,(w@chol).T))
    if np.linalg.matrix_rank(basis)!=5:
        raise ValueError("Dependent ring contrasts")
    rotation = np.linalg.qr(basis,mode="complete")[0].T@whiten
    parts = {}
    for name,block in (("tilt",rotation[1:2]),("curvature",rotation[2:3]),
                       ("bends",rotation[3:5]),("remainder",rotation[5:])):
        def loss(v,model):
            return float(np.linalg.norm(block@(2*np.log10(v/model)))**2)
        start = loss(vr,n)-loss(vr,q)
        end = loss(vc,n)-loss(vc,q)
        change = (2*(block.T@(block@(2*np.log10(q/n)))))*(2*np.log10(vc/vr))
        np.testing.assert_allclose(change.sum(),end-start,atol=1.e-9,rtol=1.e-9)
        parts[name] = dict(rotation_gap2=start,circular_gap2=end,change_by_ring=change.tolist())
    # Direct contrast likelihood retains the off-diagonal covariance of shared rings.
    def contrast_loss(v,model):
        residual = w@(2*np.log10(v/model))
        return residual@np.linalg.solve(w@c@w.T,residual)
    for field,v in (("rotation_gap2",vr),("circular_gap2",vc)):
        np.testing.assert_allclose(parts["bends"][field],contrast_loss(v,n)-contrast_loss(v,q),
                                   atol=1.e-9,rtol=1.e-9)
    return parts


def archived_joint(r,profile,anchors,grids):
    """Require the same NFW parameters for absolute speeds and both local bends."""
    from rar_continuous_halo import joint_fit,halo_structure,transforms
    idx = profile["scored_indices"]
    obs = profile["observations"]["circular"]
    settings = []
    for h in (.2,.65):
        fields = {}
        for box,mesh in grids:
            row, = [s for s in profile["settings"] if (s["height_kpc"],s["box_kpc"],s["mesh"])==(h,box,mesh)]
            fields[f"{box}_{mesh}"] = np.asarray(row["baryon_kms"])[idx]**2,np.asarray(row["qumond_kms"])[idx]
        for name,group in anchors.items():
            nominal, = [halo for halo in group if halo["stellar_offset_dex"]==halo["concentration_offset_dex"]==0]
            m0 = nominal["dmo_m200c_msun"]
            nominal_dark = dm_v2(r,m0,*halo_structure(m0,0.))
            bounds = {}
            mass = [halo["dmo_m200c_msun"] for halo in group]
            fit = joint_fit(r,fields,obs["speed_kms"],profile["weights"],obs["cov_dex2"],(min(mass),max(mass)))
            for box,mesh in grids:
                row, = [s for s in profile["settings"] if (s["height_kpc"],s["box_kpc"],s["mesh"])==(h,box,mesh)]
                for label,scores in row["scores"]["circular"][name].items():
                    tag = f"{box}_{mesh}/{label}"
                    speed = np.sqrt(fields[f"{box}_{mesh}"][0]+nominal_dark)
                    gap = 2*np.log10(np.asarray(obs["speed_kms"])/speed)
                    matrices = transforms(np.asarray(profile["weights"]),np.asarray(obs["cov_dex2"][label]))
                    for key,metric in scores.items():
                        np.testing.assert_allclose(np.linalg.norm(matrices[key]@gap),metric["nominal_nfw"],
                                                   atol=1.e-10,rtol=1.e-10)
                        if key in ("full","bends"):
                            bounds[f"{tag}/{key}"] = (metric["fitted_nfw"]["lower"]-metric["qumond"],
                                                     metric["nominal_nfw"]-metric["qumond"])
                        for comparison in (fit["shared"],fit["individual"][tag]):
                            actual = comparison["distances"][tag]
                            np.testing.assert_allclose(actual["qumond"][key],metric["qumond"],atol=1.e-10,rtol=1.e-10)
                            if actual["nfw"][key]<metric["fitted_nfw"]["lower"]-1.e-9:
                                raise ValueError("Witness violates archived lower bound")
            fit["archive_check"] = archive_bounds(bounds,fit["shared"],m0)
            settings.append(dict(height_kpc=h,anchor=name,**fit))
    return dict(source_job=1749741,radii_kpc=r.tolist(),observation="circular",
                objective="max of full and bends NFW minus QUMOND distances",settings=settings)

def archive_bounds(bounds,shared,mass):
    """Bracket the shared optimum independently using archived marginal limits."""
    if not bounds or not np.isfinite(list(bounds.values())).all():
        raise ValueError("Invalid archived constraints")
    active = [max(bounds,key=lambda key:bounds[key][i]) for i in (0,1)]
    lo,hi = [float(bounds[key][i]) for i,key in enumerate(active)]
    if (any(a>b+1.e-9 for a,b in bounds.values()) or
            max(lo,shared["lower"])>min(hi,shared["upper"])+1.e-9):
        raise ValueError("Joint fit contradicts archived marginal or nominal limits")
    status = "strict_improvement" if hi < -1.e-9 else "excluded" if lo>1.e-9 else "unresolved"
    return dict(lower=lo,lower_constraint=active[0],upper=hi,upper_constraint=active[1],
                nominal_mass_msun=mass,nominal_offset_dex=0.,status=status)
