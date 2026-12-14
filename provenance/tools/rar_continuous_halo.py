"""Bound the best common NFW match across all supplied bends at fixed baryons."""
import numpy as np

from ngc2403_external_halo import dm_v2, halo_structure, nfw_f
from rar_zoom_equal_gbar import design
from rar_shared_ring_box import model_contact


def slope(x):
    return (x/(1+x))**2/nfw_f(x)


def bound(r, b, q, w, mass_range, cells=128):
    """Enclose min over log mass and concentration offset of max absolute bend gap in dex."""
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
    gap = np.log10(q**2/(b+dark)) @ w.T
    objective = np.max(abs(gap),axis=2)
    i,j = np.unravel_index(objective.argmin(),objective.shape)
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
    def variation(a,z):
        return (abs((a+z)@w.T)+(z-a)@abs(w.T))/2
    dm = variation(f0*(1-s1/3+alpha[:-1]*t1), f1*(1-s0/3+alpha[1:]*t0))
    ds = variation(f0*t0,f1*t1)
    # Every point has a corner within half a cell on each coordinate.
    err = (dm*(lm[1]-lm[0])+ds*(dc[1]-dc[0]))/2 + 1.e-12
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
    return dict(mass_range_msun=[float(low),float(high)],cells_per_axis=cells,
                lower_dex=minimum,upper_dex=float(objective[i,j]),witness_mass_msun=float(m[i,0,0]),
                witness_offset_dex=float(dc[j]),witness_gap_dex=gap[i,j].tolist(),
                single_bend_crossings=crossing.tolist(), speed_contact=contact)


def continuous(r,b,q,pairs,anchors):
    if not pairs:
        return None
    w = design(r,pairs,balance=True)
    used = np.any(w!=0,axis=0)
    result = {}
    for name,group in anchors.items():
        masses = [case["dmo_m200c_msun"] for case in group]
        for case in group:
            rv,c = halo_structure(case["dmo_m200c_msun"],case["concentration_offset_dex"])
            np.testing.assert_allclose([rv,c],[case["r200c_kpc"],case["c200c"]],rtol=1e-10,atol=0.)
        domain = (min(masses),max(masses))
        bends = bound(r,b,q,w,domain)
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
