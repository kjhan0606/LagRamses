"""Apply frozen LOS decisions to the DDO 52 grid of spherical halo prescriptions."""
from itertools import product
import numpy as np

from ddo52_fixed_field import halo_parameters, dm_v2, dc14_dm_v2
from ngc1744_beam_transfer import apertures, beam_weights, velocities, KPC_PER_ARCSEC, M_PER_KPC
from ngc1744_sky_margin import MORPHS, RADII, oriented_score
from ngc1744_streaming import Streaming

OFFSETS = tuple(product((-.15,0.,.15),(-.11,0.,.11)))


def predictions(points,flux,cov,planes,morph,report,stellar):
    """Apply the halo at each emitter before projecting and mixing velocities."""
    nominal = [report[k] for k in ("m200_msun","r200_kpc","c200")]
    np.testing.assert_allclose(nominal,halo_parameters(stellar,0.,0.),rtol=1e-12,atol=0)
    original,outside,g = velocities(points,planes,morph,report,with_baryons=True)
    targets = apertures()
    weights,valid = beam_weights(points,flux,targets,cov)
    xy = points*KPC_PER_ARCSEC
    radius = np.linalg.norm(xy,axis=1)
    use = (radius>0)&~outside
    r = radius[use]
    x,y = np.divide(xy.T,radius,out=np.zeros_like(xy.T),where=radius>0)
    for ds,dc in OFFSETS:
        params = halo_parameters(stellar,ds,dc)
        for model in ("nfw","dc14"):
            row = dict(profile=model,stellar_offset_dex=ds,concentration_offset_dex=dc,
                       m200_msun=params[0],r200_kpc=params[1],c200=params[2])
            if model=="nfw":
                v2 = dm_v2(r,*params)
            else:
                try:
                    v2,meta = dc14_dm_v2(r,stellar,*params)
                except ValueError as exc:
                    if not str(exc).startswith("Stellar-to-dark mass ratio outside DC14 calibration"):
                        raise
                    yield dict(row,reason=str(exc)),None
                    continue
                row.update(meta)
            total = g*radius*M_PER_KPC/1.e6
            total[use] += v2
            speed = Streaming(0.,0.,None).project(radius,total,x,y)
            speed[outside] = np.nan
            if ds==dc==0 and model=="nfw":
                np.testing.assert_allclose(speed,original["nfw"],rtol=1e-11,atol=1e-10)
            bad = ~np.isfinite(speed)
            mixed = weights@np.where(bad,0.,speed)
            mixed[~valid | ((weights@bad.astype(float))>0)] = np.nan
            yield row,mixed.reshape(targets.shape[:-1])


def decision(fit,los):
    if los is None:
        return dict(status="outside_calibration")
    score = oriented_score(fit,los)
    if score is None:
        return dict(status="missing_or_ambiguous")
    idx = np.searchsorted(RADII,fit["triplets_kpc"])
    side = float((los[0,idx]-los[1,idx]).mean())
    clearance = fit["qumond_above_kms"]-score
    return dict(status="rotation_lost" if side<=0 else
                "preserved" if clearance>0 else "threshold_lost",
                score_kms=score,side_difference_kms=side,clearance_kms=clearance)


def audit(samples,report):
    output = {}
    for morph in MORPHS:
        fit = report[morph]
        if fit["rotation"]["status"]!="conditional":
            output[morph] = dict(status="no_oriented_score")
            continue
        rows = []
        for label in report["scenarios"]:
            group = samples[label,morph]
            expected = {(p,s,c) for p in ("nfw","dc14") for s,c in OFFSETS}
            for meta,los in group:
                key = meta["profile"],meta["stellar_offset_dex"],meta["concentration_offset_dex"]
                if key not in expected:
                    raise ValueError("Duplicate or unexpected halo")
                expected.remove(key)
                rows.append(dict(scenario=label,**meta,**decision(fit,los)))
            if expected:
                raise ValueError("Incomplete halo grid")
        summary = dict(rows=rows)
        for p in ("nfw","dc14"):
            subset = [r for r in rows if r["profile"]==p]
            ok = bool(subset) and all(r["status"]=="preserved" for r in subset)
            result = dict(status="preserved" if ok else "abstain",total=len(subset),
                          counts={s:sum(r["status"]==s for r in subset)
                                  for s in sorted({r["status"] for r in subset})})
            if ok:
                result["joint_strict_limit_kms"] = min(fit["rotation"]["joint_strict_limit_kms"],
                    min(min(r["clearance_kms"],r["side_difference_kms"]/2) for r in subset))
            summary[p] = result
        output[morph] = summary
    return output


def cross_tracers(original,clipped,tracer):
    """Keep the QUMOND sign and threshold under both tracers for every halo."""
    result = {}
    for morph in MORPHS:
        ref,alt,control = original[morph],clipped[morph],tracer[morph]
        if control["status"]=="no_oriented_score":
            if ref!=control or alt!=control:
                raise ValueError("Inconsistent score availability")
            result[morph] = dict(status="no_oriented_score")
            continue
        def index(group):
            rows = group["rows"]
            data = {(r["scenario"],r["profile"],r["stellar_offset_dex"],r["concentration_offset_dex"]):r
                    for r in rows}
            if not data or len(data)!=len(rows):
                raise ValueError("Missing or duplicate tracer cases")
            return data
        x,y = index(ref),index(alt)
        if x.keys()!=y.keys():
            raise ValueError("Different halo cases across tracers")
        checks = {r["scenario"]:r for r in control["rows"] if r["model"]=="nfw"}
        if set(checks)!={key[0] for key in x}:
            raise ValueError("Different photometric cases")
        rows = []
        for key,a in x.items():
            b = y[key]
            for field in ("m200_msun","r200_kpc","c200"):
                if a[field]!=b[field]:
                    raise ValueError("Tracer changed the halo")
            row = dict(scenario=key[0],profile=key[1],stellar_offset_dex=key[2],
                       concentration_offset_dex=key[3],original=a["status"],clipped=b["status"])
            if "score_kms" in a and "score_kms" in b and min(a["side_difference_kms"],b["side_difference_kms"])>0:
                row.update(shift_kms=b["score_kms"]-a["score_kms"],
                           threshold_crossed=bool(a["clearance_kms"]*b["clearance_kms"]<0))
                if key[1:]==("nfw",0.,0.):
                    check = checks[key[0]]
                    np.testing.assert_allclose([row["shift_kms"],b["clearance_kms"],b["side_difference_kms"]],
                        [check["shift_kms"],check["clearance_kms"],check["side_difference_kms"]],
                        rtol=1.e-10,atol=1.e-9)
            rows.append(row)
        summary = dict(rows=rows,clipped=alt)
        for family in ("nfw","dc14"):
            checks_for_family = (ref[family],alt[family],control)
            item = summary[family] = dict(status="abstain")
            if all(c["status"]=="preserved" for c in checks_for_family):
                item.update(status="preserved",joint_strict_limit_kms=min(
                    c["joint_strict_limit_kms"] for c in checks_for_family))
        result[morph] = summary
    return result
