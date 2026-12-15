"""Change only quadrature sampling in a locked CDM cutout projection."""
import numpy as np

from rar_zoom_equal_gbar import CASES, projected_profiles, native_leaf_sets
from rar_zoom_projected_shape import projected_logs


def subdivision(a,b):
    x,y = np.asarray(a,float),np.asarray(b,float)
    if (min(len(x),len(y))<2 or not np.isfinite(y).all() or not np.all(np.diff(y)>0)
            or (len(y)-1)%(len(x)-1)):
        raise ValueError("Expected nested quadrature grids")
    factor = (len(y)-1)//(len(x)-1)
    if not np.allclose(x,y[::factor],rtol=1.e-13,atol=1.e-13):
        raise ValueError("Quadrature nodes moved")
    return factor


def samples(report,r,used):
    count = report["projection_plan"]["view"].get("azimuths",64)
    angles = np.arange(count)*2*np.pi/count
    for case in CASES:
        row = report["cases"][case]
        if (not np.array_equal(row["radii_kpc"],r) or
                not np.allclose(row["azimuths_rad"],angles,atol=1.e-13,rtol=1.e-13)):
            raise ValueError("Inconsistent angular or radial grid")
    profiles = projected_profiles(report,r,dense=count>8)
    if not profiles:
        raise ValueError("Missing projected velocity profiles")
    return {case:{stage:projected_logs(series,used) for stage,series in stages.items()}
            for case,stages in profiles.items()}


def compare(base,fine,result):
    from rar_zoom_pair_power import projection_support
    if not result.get("projection_plan_verified"):
        raise ValueError("Require verified projection and gravity lock")
    r = np.asarray(result["radii_kpc"])
    s = np.asarray(fine["cases"]["base"]["radii_kpc"])
    radial = subdivision(r,s)
    a,b = [x["projection_plan"]["view"] for x in (base,fine)]
    for key in ("inclination_deg","systemic_kms","beam_cov_kpc2"):
        if a[key] != b[key]:
            raise ValueError("Changed sky geometry or beam")
    if not np.array_equal(np.array(a["indices"])*radial,b["indices"]):
        raise ValueError("Changed physical triplet")
    if ("heights_kpc" in a) != ("heights_kpc" in b):
        raise ValueError("Changed projection thickness")
    vertical = subdivision(a["heights_kpc"],b["heights_kpc"]) if "heights_kpc" in a else 1
    angular,rem = divmod(b.get("azimuths",64),a.get("azimuths",64))
    if rem or angular<1 or max(radial,angular,vertical)==1:
        raise ValueError("Expected a finer nested quadrature")
    for case in CASES:
        for key in ("source","disc_normal","major"):
            if base["cases"][case][key] != fine["cases"][case][key]:
                raise ValueError("Changed force reconstruction or disc")
    # Identical source metadata alone cannot detect changed force samples.
    def shared_fields(report):
        yield report["native"]
        for case in CASES:
            for field in ("baryon","halo","qumond"):
                yield report["cases"][case]["fields"][field]
    for old,new in zip(shared_fields(base),shared_fields(fine),strict=True):
        x,y = (np.asarray(row["inward_m_s2"],float) for row in (old,new))
        if (x.shape!=(len(r),a.get("azimuths",64)) or y.shape!=(len(s),b.get("azimuths",64))
                or not np.isfinite(x).all() or not np.isfinite(y).all()
                or not np.allclose(x,y[::radial,::angular],rtol=1.e-10,atol=1.e-22)):
            raise ValueError("Gravity changed at shared quadrature nodes")
    used = np.isin(r,result["used_radii_kpc"])
    selected = np.zeros(len(s),bool)
    selected[::radial] = used
    covered = projection_support(fine,s)
    if not np.isin(s[selected],covered).all():
        raise ValueError("Lost planned radial coverage")
    left,right = samples(base,r,used),samples(fine,s,selected)
    leaves = native_leaf_sets(fine["native"],s,fine["cases"]["base"]["azimuths_rad"])
    support = None
    if leaves is not None:
        index = {x:i*radial for i,x in enumerate(r)}
        support = []
        for pair in result["retained_pairs"]:
            sets = [leaves[index[x]] for x in pair["inner_kpc"]+pair["outer_kpc"]]
            union = set().union(*sets)
            support.append(0 not in union and sum(map(len,sets))==len(union))
    part = result["tracer_profile"]
    fits = dict(shape=part["shape"],bends=result["balanced_pairs"],outside_bends=part["outside_bends"])
    rows = []
    for case in CASES:
        for stage,(x,missing) in left[case].items():
            y,lost = right[case][stage]
            changes = {}
            for key in ("halo","native","gas"):
                if any(k not in z for z in (x,y) for k in ("qumond",key)):
                    changes[key] = None
                    continue
                g,h = (z["qumond"]-z[key] for z in (x,y))
                shifts = {}
                for label,fit in fits.items():
                    if not fit["rank"] or fit["worst_linear_gap_lower"]<=1.e-10:
                        shifts[label] = None
                        continue
                    w = np.asarray(fit["ring_weights_per_dex"])
                    lo,hi = float(w@g),float(w@h)
                    bound = float(abs(w)@abs(h-g))
                    shifts[label] = dict(original=lo,refined=hi,change=hi-lo,
                        absolute_weighted_change=bound,
                        sign_reversed=None if min(abs(lo),abs(hi))<=1.e-10 else (lo>0)!=(hi>0))
                changes[key] = dict(ring_change_dex=(h-g).tolist(),scores=shifts)
            rows.append(dict(case=case,stage=stage,original_rejected=missing,
                             refined_rejected=lost,qumond_minus=changes))
    return dict(radial_factor=radial,angular_factor=angular,height_factor=vertical,
                refined_pair_leaf_support=support,rows=rows)
