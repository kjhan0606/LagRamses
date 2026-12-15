"""Compare fixed and disc-linked halo calibration using archived 256 kpc fields."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ngc2403_external_halo import dm_v2, halo_parameters, nfw_f


def models(disc_mass, kroupa_mass):
    # The conversion for the reference M/L choices is a sensitivity assumption.
    return {"fixed_kroupa": kroupa_mass/1.06, "disc_direct": disc_mass,
            "disc_divided_by_1p06": disc_mass/1.06}


def evaluate(rows, weights, idx, mass, ds, dc, distance=3.16, inclination=63.):
    ratio = distance/3.16
    r = rows["radius_kpc"]*ratio
    m, rh, c = halo_parameters(mass*ratio**2, ds, dc)
    n2 = rows["vbar"]**2*ratio + dm_v2(r,m,rh,c)
    q2 = rows["vqumond"]**2*ratio
    vobs = rows["vobs"]*np.sin(np.deg2rad(63.))/np.sin(np.deg2rad(inclination))
    outer = rows["radius_kpc"]>=10
    if not np.isfinite([n2,q2,vobs]).all() or min(n2.min(),q2.min(),vobs.min())<=0:
        raise ValueError("Invalid speed")
    def residual(v2):
        return float(np.mean((np.sqrt(v2)-vobs)[outer]))
    return dict(stellar_offset_dex=ds, concentration_offset_dex=dc,
                distance_mpc=distance,inclination_deg=inclination,
                m200_msun=m,r200_kpc=rh,concentration=c,
                nfw_minus_qumond_bend_dex=float(weights@np.log10(n2[idx]/q2[idx])),
                nfw_outer_kms=residual(n2),qumond_outer_kms=residual(q2))


def compare(rows, w, idx, mass):
    r = rows["radius_kpc"]
    if not np.isfinite(mass) or mass <= 0 or not np.all(np.isfinite(r) & (r > 0)) or not np.any(r >= 10):
        raise ValueError("Invalid mass or radii")
    def at(ds, dc, *geometry):
        return evaluate(rows,w,idx,mass,ds,dc,*geometry)
    nominal = []
    crossings = []
    for ds in (-.15,0.,.15):
        endpoints = [at(ds,dc) for dc in (-.11,0.,.11)]
        nominal.extend(endpoints)
        def gap(dc):
            return at(ds,dc)["nfw_minus_qumond_bend_dex"]
        for a,b in zip(endpoints[:-1],endpoints[1:]):
            if a["nfw_minus_qumond_bend_dex"]*b["nfw_minus_qumond_bend_dex"] < 0:
                dc = brentq(gap,a["concentration_offset_dex"],b["concentration_offset_dex"])
                if abs(gap(dc))>1e-10:
                    raise ArithmeticError("Unresolved crossing")
                crossings.append(at(ds,dc))
        crossings.extend(x for x in endpoints if x["nfw_minus_qumond_bend_dex"]==0)
    # Paper I Appendix B. Check the radius conditions for each new calibration.
    upper = at(-.15,.11,3.32,66.)
    rmax = rows["radius_kpc"].max()*3.32/3.16
    rmin_halo = at(.15,0.,3.,60.)["r200_kpc"]
    ymax = upper["concentration"]*rmax/upper["r200_kpc"]
    slope = ymax**2/((1+ymax)**2*nfw_f(ymax))
    if rmax>=rmin_halo or slope<=1:
        raise ValueError("Outer monotonicity proof does not apply")
    return dict(anchor_msun_at_3p16=mass,nominal_geometry=nominal,
                bracketed_matches=crossings,maximum_outer_residual=upper,
                max_radius_kpc=rmax,min_halo_radius_kpc=rmin_halo,
                bounding_halo_min_log_mass_slope=slope)


def required_anchor(rows, w, idx, lower=2.75e9, upper=5e10):
    """Invert only the halo calibration. Hold the measured disc field fixed."""
    if not 0 < lower < upper:
        raise ValueError("Invalid anchor interval")
    # Verify Appendix B at the smallest mass. As mass increases, R200 grows
    # and c/R200 decreases (d ln c/d ln M < 0.29 < 1/3).
    low = compare(rows,w,idx,lower)["maximum_outer_residual"]["nfw_outer_kms"]
    def endpoint(mass):
        return evaluate(rows,w,idx,mass,-.15,.11,3.32,66.)
    high = endpoint(upper)["nfw_outer_kms"]
    summary = dict(interval_msun=[lower,upper], endpoint_kms=[low,high])
    if low > 0 or high < 0:
        return dict(summary,status="below_interval" if low > 0 else "above_interval")
    root = brentq(lambda m: endpoint(m)["nfw_outer_kms"],lower,upper)
    match = endpoint(root)
    if abs(match["nfw_outer_kms"]) > 1e-8:
        raise ArithmeticError("Unresolved outer residual")
    return dict(summary,status="matched",anchor_msun_at_3p16=root,match=match)


def joint_fraction(rows, w, idx, mass, bounds):
    """Bound the least fractional speed perturbation for both summaries."""
    w = np.asarray(w, float)
    idx = np.asarray(idx)
    outer = rows["radius_kpc"] >= 10
    if (idx.shape != (6,) or len(np.unique(idx)) != 6 or np.any(outer[idx])
            or w.shape != (6,) or not np.isfinite(w).all() or abs(w.sum()) > 1e-12
            or np.sum(abs(w)) == 0):
        raise ValueError("Need disjoint rings and balanced nonzero weights")
    obs = rows["vobs"]
    qgap = float(2*w@np.log10(rows["vqumond"][idx]/obs[idx]))

    def witness(point, model):
        scale = np.sin(np.deg2rad(63.))/np.sin(np.deg2rad(point["inclination_deg"]))
        gap = qgap + (point["nfw_minus_qumond_bend_dex"] if model == "nfw" else 0.)
        bend = float(np.tanh(abs(gap)*np.log(10)/(2*np.sum(abs(w)))))
        outer_shift = float(point[model+"_outer_kms"]/(scale*obs[outer].mean()))
        shifts = np.sign(gap*w)*bend
        np.testing.assert_allclose(2*w@np.log10(1+shifts),gap,rtol=0,atol=1e-12)
        return dict(bend_gap_dex=gap,bend_shifts=shifts.tolist(),outer_shift=outer_shift,
                    fraction=max(bend,abs(outer_shift)),parameters=point)

    # The NFW upper speed bound and the minimum observed mean coincide.
    top = bounds["maximum_outer_residual"]
    high = witness(top,"nfw")
    floor = max(0.,-high["outer_shift"])
    candidates = [high]+[witness(p,"nfw") for p in
                         bounds["nominal_geometry"]+bounds["bracketed_matches"]]
    best = min(candidates,key=lambda x:x["fraction"])
    if best["fraction"] < floor-1e-12:
        raise ArithmeticError("Outer bound violated")

    # QUMOND has a geometry-independent bend. Its mean speed ratio increases
    # continuously along the diagonal connecting the two extreme geometries.
    def along(t):
        return evaluate(rows,w,idx,mass,0.,0.,3.+.32*t,60.+6*t)
    qlo, qhi = along(0.), along(1.)
    if qlo["qumond_outer_kms"] >= 0:
        qpoint = qlo
    elif qhi["qumond_outer_kms"] <= 0:
        qpoint = qhi
    else:
        qpoint = along(brentq(lambda t: along(t)["qumond_outer_kms"],0.,1.))
    q = witness(qpoint,"qumond")
    q["parameters"] = {k:qpoint[k] for k in ("distance_mpc","inclination_deg","qumond_outer_kms")}
    return dict(nfw_lower=floor,nfw_witness=best,
                nfw_bound_attained=bool(abs(best["fraction"]-floor)<1e-12),
                qumond_minimum=q)


def run(root):
    archive = json.loads((root/"ngc2403_bend_data_1749496/bends.json").read_text())
    table = np.genfromtxt(root/"ngc2403_external_halo_1324385/rings.csv",delimiter=",",names=True)
    stars = np.genfromtxt(root/"ngc2403_fr02_boxes_20261118/population/masses.csv",delimiter=",",names=True,dtype=None,encoding="utf8")
    masses = dict(zip(stars["stellar_ml"],stars["stellar_mass_msun"]))
    obs = archive["observation"]
    w = np.asarray(obs["weights"])
    out = {}
    for ml,limit in ((.5,-22.183573029599412),(.7,-19.26095521896514)):
        rows = table[table["stellar_ml"]==ml]
        r = rows["radius_kpc"]
        if len(r)!=64 or (r>=10).sum()!=22 or not np.all(np.diff(r)>0):
            raise ValueError("Changed radial selection")
        idx = np.searchsorted(r,obs["radii_kpc"])
        np.testing.assert_array_equal(r[idx],obs["radii_kpc"])
        result = {name:compare(rows,w,idx,mass) for name,mass in models(masses[ml],masses[.29]).items()}
        np.testing.assert_array_equal(rows["vobs"][idx],obs["v_km_s"])
        for case in result.values():
            case["joint_fraction"] = joint_fraction(rows,w,idx,case["anchor_msun_at_3p16"],case)
        baseline = result["fixed_kroupa"]
        ref, = [a["model"] for a in archive["cases"] if a["stellar_ml"]==ml]
        np.testing.assert_allclose([v["nfw_minus_qumond_bend_dex"] for v in baseline["nominal_geometry"]],
                                   np.array(ref["nfw_dex"][0])-ref["qumond_dex"][0],rtol=0,atol=1e-11)
        np.testing.assert_allclose(baseline["maximum_outer_residual"]["nfw_outer_kms"],limit,rtol=0,atol=1e-8)
        critical = required_anchor(rows,w,idx)
        if critical["status"] == "matched":
            critical["dex_above_anchor"] = {
                k:float(np.log10(critical["anchor_msun_at_3p16"]/v["anchor_msun_at_3p16"]))
                for k,v in result.items()}
        result["outer_zero_threshold"] = critical
        out[str(ml)] = result
    return out


if __name__=="__main__":
    print(json.dumps(run(Path("provenance/results")),indent=2,allow_nan=False))
