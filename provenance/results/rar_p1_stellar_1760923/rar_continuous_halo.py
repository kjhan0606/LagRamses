"""Bound the best common NFW match across all supplied bends at fixed baryons."""
import numpy as np

from ngc2403_external_halo import dm_v2, halo_structure, nfw_f
from rar_zoom_equal_gbar import design
from ngc2403_joint_shape import shape_coordinates
from rar_shared_ring_box import model_contact


def slope(x):
    return (x/(1+x))**2/nfw_f(x)


def sensitivity(r, v, err):
    """Assumed log-acceleration covariances, never an estimate of the beam."""
    r,v,err = (np.asarray(x,float) for x in (r,v,err))
    if (v.shape!=r.shape or err.shape!=r.shape or r.ndim!=1 or not np.isfinite([r,v,err]).all()
            or np.any(np.diff(r)<=0) or np.any(err<=0) or np.any(v<=err)):
        raise ValueError("Invalid pilot speeds or radii")
    sigma = 2*err/(v*np.log(10))
    return {"diagonal": np.diag(sigma**2),
            "exponential_1kpc": np.outer(sigma,sigma)*np.exp(-abs(r[:,None]-r[None,:]))}


def transforms(w,cov):
    """Compare identical rings with fixed normalization, free normalization and bends."""
    n = w.shape[1]
    if (cov.shape!=(n,n) or not np.isfinite(cov).all()
            or not np.allclose(cov,cov.T,rtol=1e-12,atol=0)):
        raise ValueError("Invalid covariance")
    eig = np.linalg.eigvalsh(cov)
    if eig[0]<=1.e-12*eig[-1]:
        raise ValueError("Singular covariance")
    chol = np.linalg.cholesky(cov)
    full = np.linalg.solve(chol,np.eye(n))
    shape = shape_coordinates(np.diff(np.eye(n),axis=0),chol)
    bends = shape_coordinates(w,chol)
    if not np.allclose(w.sum(axis=1),0,atol=1e-12):
        raise ValueError("Expected normalization-free bends")
    return dict(full=full,free_scale=shape,bends=bends)


def partition(ring_gap, matrices, entries, envelope):
    """Same-halo squared distances and a cellwise upper limit on the bend share."""
    full, shape, bends = (matrices[k] for k in ("full","free_scale","bends"))
    # In whitened coordinates the normalization direction is L^-1 1.
    axis = full @ np.ones(len(full))
    axis /= np.linalg.norm(axis)
    rows = np.linalg.solve(full.T,bends.T).T
    basis = np.vstack((axis,rows))
    np.testing.assert_allclose(basis@basis.T,np.eye(len(basis)),atol=1.e-10,rtol=0.)
    complement = np.linalg.qr(basis.T,mode="complete")[0][:,len(basis):].T @ full
    norm2 = (ring_gap @ (axis @ full))**2
    other2 = np.sum((ring_gap@complement.T)**2,axis=-1)
    bend2 = np.sum((ring_gap@bends.T)**2,axis=-1)
    shape2 = other2+bend2
    np.testing.assert_allclose(shape2,np.sum((ring_gap@shape.T)**2,axis=-1),rtol=1.e-9,atol=1.e-16)
    np.testing.assert_allclose(norm2+shape2,np.sum((ring_gap@full.T)**2,axis=-1),rtol=1.e-9,atol=1.e-16)
    for key,grid in (("full",norm2+shape2),("free_scale",shape2),("bends",bend2)):
        entry = entries[key]
        index = entry.pop("_corner")
        np.testing.assert_allclose(grid[index],entry["upper"]**2,rtol=1.e-9,atol=1.e-16)
        entry["same_halo_squared"] = dict(normalization=float(norm2[index]),
                                          other_shape=float(other2[index]),bends=float(bend2[index]))
    # For every nearest-corner quadrant bound B from above and the orthogonal
    # remainder R from below. B²/(B²+R²) increases with B and decreases with R.
    be, re = envelope(bends), envelope(complement)
    bc, rc = abs(ring_gap@bends.T), abs(ring_gap@complement.T)
    limit = 0.
    for a in (0,1):
        for d in (0,1):
            ix = np.s_[a:a+be.shape[0],d:d+be.shape[1]]
            hi = np.sum((bc[ix]+be)**2,axis=-1)
            lo = np.sum(np.maximum(0.,rc[ix]-re)**2,axis=-1)
            limit = max(limit,float(np.max(hi/(hi+lo))))
    # Avoid reporting a fraction at a numerically unresolved shape match.
    resolved = shape2 > 1.e-20*np.maximum(1.,norm2)
    sampled = float(np.max(bend2[resolved]/shape2[resolved])) if resolved.any() else None
    if not np.isfinite(limit) or (sampled is not None and sampled>limit+1.e-10):
        raise ValueError("Invalid same-halo bend share")
    return dict(other_shape_rank=len(complement),sampled_max_bend_share=sampled,
                upper_bend_share=limit,shape_separated=entries["free_scale"]["lower"]>0.)


def halo_mesh(r,b,q,w,mass_range,cells):
    """Log speed residuals and half-cell variation bounds for any linear projection."""
    r,b,q,w = (np.asarray(x,float) for x in (r,b,q,w))
    low, high = mass_range
    if (not 1e9 <= low < high <= 1e14 or cells<2 or r.ndim!=1 or not len(r)
            or b.shape!=r.shape or q.shape!=r.shape or w.ndim!=2 or w.shape[1]!=len(r) or not len(w)
            or np.any(np.abs(w).sum(axis=1)==0) or not np.isfinite(w).all() or not np.isfinite([r,b,q]).all()
            or np.any(np.diff(r)<=0) or np.min([r,b,q])<=0 or r[-1]>=halo_structure(low,0)[0]):
        raise ValueError("Invalid subvirial halo domain")
    # log10 M and log10(c/c_fid(M)) are independent coordinates.
    lm, dc = np.linspace(*np.log10([low,high]),cells+1), np.linspace(-.11,.11,cells+1)
    m = 10**lm[:,None,None]
    rv, c = halo_structure(m,dc[None,:,None])
    x = c*r/rv
    dark = dm_v2(r,m,rv,c)
    ring_gap = np.log10(q**2/(b+dark))
    # c and x decrease with mass throughout the admitted domain. At fixed offset
    # dark V² increases with mass since 1-S(x)/3-0.11*(S(x)-S(c)) > 0.
    frac = dark/(b+dark)
    sx, sc = slope(x), slope(c)
    y = (m*.704/2.e18)**.4
    alpha = -.110+.4*y/(1+y)
    if np.any(alpha>=0):
        raise ValueError("Nondecreasing fiducial concentration")
    f0,f1 = frac[:-1,:-1],frac[1:,1:]
    s0,s1 = sx[:-1,1:],sx[1:,:-1]
    t0,t1 = np.maximum(0,s0-sc[1:,:-1]),s1-sc[:-1,1:]
    # Bound gradients of log total V² at every ring before projecting onto W.
    def envelope(t):
        def variation(a,z):
            return (abs((a+z)@t.T)+(z-a)@abs(t.T))/2
        dm = variation(f0*(1-s1/3+alpha[:-1]*t1), f1*(1-s0/3+alpha[1:]*t0))
        ds = variation(f0*t0,f1*t1)
        return (dm*(lm[1]-lm[0])+ds*(dc[1]-dc[0]))/2 + 1.e-12
    return m,dc,ring_gap,envelope


def bound(r, b, q, w, mass_range, cells=128, *, covariances=None):
    """Enclose min over log mass and concentration offset of max absolute bend gap in dex."""
    r,b,q,w = (np.asarray(x,float) for x in (r,b,q,w))
    low,high = mass_range
    m,dc,ring_gap,envelope = halo_mesh(r,b,q,w,mass_range,cells)
    gap = ring_gap @ w.T
    objective = np.max(abs(gap),axis=2)
    i,j = np.unravel_index(objective.argmin(),objective.shape)
    # Every point has a corner within half a cell on each coordinate.
    err = envelope(w)
    distances, shares = {}, {}
    for label,cov in (covariances or {}).items():
        entries = {}
        previous = np.inf
        matrices = transforms(w,cov)
        for key,t in matrices.items():
            delta = abs(ring_gap @ t.T)
            radius = envelope(t)
            upper_grid = np.linalg.norm(delta,axis=2)
            if np.any(upper_grid > previous+1.e-8):
                raise ValueError("Compression increased separation")
            previous = upper_grid
            u,v = np.unravel_index(upper_grid.argmin(),upper_grid.shape)
            lower_grid = min(float(np.min(np.linalg.norm(np.maximum(0.,
                delta[a:a+cells,d:d+cells]-radius),axis=2))) for a in (0,1) for d in (0,1))
            entries[key] = dict(_corner=(u,v),rank=len(t),lower=lower_grid,upper=float(upper_grid[u,v]),
                                mass_msun=float(m[u,0,0]),offset_dex=float(dc[v]))
        shares[label] = partition(ring_gap,matrices,entries,envelope)
        distances[label] = entries
    distance = abs(gap)
    minimum = max(0., min(float(np.min(np.max(distance[a:a+cells,d:d+cells]-err,axis=2)))
                          for a in (0,1) for d in (0,1)))
    if not np.isfinite(gap).all() or not np.isfinite(err).all() or minimum > objective[i,j]:
        raise ValueError("Invalid gap enclosure")
    # A small maximum bend gap is insufficient for overlap when several rows share rings.
    # One common halo supplies an attainable upper bound. Its dual is feasible everywhere.
    witness = model_contact(w,gap[i,j])
    dual = np.asarray(witness["dual_weights"])
    dual_err = err @ abs(dual)
    norm = np.abs(w).sum(axis=1)
    lower = np.inf
    for a in (0,1):
        for d in (0,1):
            corner = gap[a:a+cells,d:d+cells]
            single = np.max((abs(corner)-err)/norm,axis=2)
            combined = abs(corner@dual)-dual_err
            value = float(np.min(np.maximum(single,combined)))
            lower = min(lower,value)
    lower = max(0.,lower)
    upper = max(abs(np.asarray(witness["ring_difference_dex"])))
    if lower > upper+1.e-12:
        raise ValueError("Inconsistent continuous speed bounds")
    crossing = (gap.min(axis=(0,1))< -1.e-12)&(gap.max(axis=(0,1))>1.e-12)
    # Only a scalar sign change proves joint contact without finding the root.
    if len(w)==1 and crossing[0]:
        lower = upper = 0.
    contact = dict(fraction_lower=float(np.tanh(np.log(10)*lower/4)),
                   fraction_upper=float(np.tanh(np.log(10)*upper/4)),
                   scalar_crossing=bool(len(w)==1 and crossing[0]), sampled_witness=witness)
    return dict(same_halo_shape=shares,conditional_distances=distances,mass_range_msun=[float(low),float(high)],cells_per_axis=cells,
                lower_dex=minimum,upper_dex=float(objective[i,j]),witness_mass_msun=float(m[i,0,0]),
                witness_offset_dex=float(dc[j]),witness_gap_dex=gap[i,j].tolist(),
                single_bend_crossings=crossing.tolist(), speed_contact=contact)


def continuous(r,b,q,pairs,anchors,*,covariances=None):
    if not pairs:
        return None
    w = design(r,pairs,balance=True)
    used = np.any(w!=0,axis=0)
    subset = {}
    for label,cov in (covariances or {}).items():
        if np.shape(cov)!=(len(r),len(r)):
            raise ValueError("Covariance does not cover the input ring grid")
        subset[label] = np.asarray(cov,float)[np.ix_(used,used)]
    result = {}
    for name,group in anchors.items():
        masses = [case["dmo_m200c_msun"] for case in group]
        for case in group:
            rv,c = halo_structure(case["dmo_m200c_msun"],case["concentration_offset_dex"])
            np.testing.assert_allclose([rv,c],[case["r200c_kpc"],case["c200c"]],rtol=1e-10,atol=0.)
        domain = (min(masses),max(masses))
        bends = bound(r[used],b[used],q[used],w[:,used],domain,covariances=subset)
        # Compare the complete speed vector on exactly the same ring support.
        full = bound(r[used],b[used],q[used],np.eye(int(used.sum())),domain)
        full["radii_kpc"] = r[used].tolist()
        full["single_ring_crossings"] = full.pop("single_bend_crossings")
        # At fixed halo any shift matching all speeds also matches the bends.
        contact = bends["speed_contact"]
        full_contact = full["speed_contact"]
        if contact["fraction_lower"] > full_contact["fraction_upper"]+1.e-12:
            raise ValueError("Bend lower bound exceeds full speed upper bound")
        bends["same_rings_full_speed"] = full
        bends["strict_information_loss"] = contact["fraction_upper"] < full_contact["fraction_lower"]-1.e-12
        result[name] = bends
    return result


def observed_scores(r, b, q, w, group, v, covs, cells=128):
    """Give the NFW family the benefit of fitting each metric to the observations."""
    masses = [case["dmo_m200c_msun"] for case in group]
    domain = min(masses), max(masses)
    nominal, = [c for c in group if c["stellar_offset_dex"] == c["concentration_offset_dex"] == 0]
    n = np.sqrt(b + dm_v2(r, nominal["dmo_m200c_msun"], nominal["r200c_kpc"], nominal["c200c"]))
    if not all(np.isfinite(x).all() and np.all(x > 0) for x in (v, q, n)):
        raise ValueError("Invalid speed")
    # The target argument in bound is now observed speed, not a QUMOND prediction.
    opt = bound(r, b, v, w, domain, cells=cells, covariances=covs)["conditional_distances"]
    result = {}
    for label, cov in covs.items():
        result[label] = {}
        for key, t in transforms(w, cov).items():
            dq, dn = (float(np.linalg.norm(t @ (2*np.log10(v/x)))) for x in (q, n))
            row = opt[label][key]
            if row["lower"] > dn + 1.e-9:
                raise ValueError("Nominal halo outside numerical bounds")
            result[label][key] = dict(qumond=dq, nominal_nfw=dn, fitted_nfw=row,
                                      fitted_nfw_minus_qumond=[row["lower"]-dq, row["upper"]-dq])
    return result


def joint_fit(r,profiles,v,w,covariances,domain,cells=128):
    """Minimize the worst NFW-minus-QUMOND distance over one common halo."""
    r,v,w = (np.asarray(x,float) for x in (r,v,w))
    if not profiles or not covariances or not np.isfinite(v).all() or np.any(v<=0):
        raise ValueError("Missing joint constraints")
    metrics = ("full","bends")
    corners = ((0,0),(0,1),(1,0),(1,1))
    def summarize(selected):
        # Each quarter cell uses its own closest corner for every constraint.
        upper = np.maximum.reduce([entry[0] for entry in selected.values()])
        lower = np.maximum.reduce([entry[1] for entry in selected.values()])
        u,j = np.unravel_index(np.argmin(upper),upper.shape)
        lo,hi = float(lower.min()),float(upper[u,j])
        if not np.isfinite([lo,hi]).all() or lo>hi+1.e-10:
            raise ValueError("Invalid joint bounds")
        mass,offset = float(m[u,0,0]),float(dc[j])
        witness = {}
        for tag,(_,_,b,matrices,targets) in selected.items():
            speed = np.sqrt(b+dm_v2(r,mass,*halo_structure(mass,offset)))
            distances = {key:float(np.linalg.norm(t@(2*np.log10(v/speed)))) for key,t in matrices.items()}
            witness[tag] = dict(nfw=distances,qumond=targets)
        value = max(row["nfw"][key]-row["qumond"][key] for row in witness.values() for key in metrics)
        np.testing.assert_allclose(value,hi,atol=1.e-10,rtol=1.e-10)
        status = "strict_improvement" if hi < -1.e-9 else "excluded" if lo>1.e-9 else "unresolved"
        return dict(lower=lo,upper=hi,status=status,mass_msun=mass,offset_dex=offset,distances=witness)
    sets = {}
    for grid,(b,q) in profiles.items():
        b,q = np.asarray(b,float),np.asarray(q,float)
        if q.shape!=r.shape or not np.isfinite(q).all() or np.any(q<=0):
            raise ValueError("Invalid QUMOND prediction")
        m,dc,gap,envelope = halo_mesh(r,b,v,w,domain,cells)
        for label,cov in covariances.items():
            matrices = transforms(w,np.asarray(cov,float))
            targets = {key:float(np.linalg.norm(t@(2*np.log10(v/q)))) for key,t in matrices.items()}
            upper = np.full(gap.shape[:2],-np.inf)
            lower = np.full((4,cells,cells),-np.inf)
            for key in metrics:
                t = matrices[key]
                values = abs(gap@t.T)
                radius = envelope(t)
                upper = np.maximum(upper,np.linalg.norm(values,axis=2)-targets[key])
                for k,(i,j) in enumerate(corners):
                    reduced = np.maximum(0.,values[i:i+cells,j:j+cells]-radius)
                    lower[k] = np.maximum(lower[k],np.linalg.norm(reduced,axis=2)-targets[key])
            tag = f"{grid}/{label}"
            if tag in sets:
                raise ValueError("Duplicate joint fit label")
            sets[tag] = upper,lower,b,matrices,targets
    return dict(cells_per_axis=cells,mass_range_msun=list(map(float,domain)),
                shared=summarize(sets),individual={k:summarize({k:x}) for k,x in sets.items()})
