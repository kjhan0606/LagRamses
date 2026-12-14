"""Freeze one six-ring statistic before testing the supplied halo family."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_equal_gbar import design


def fingerprint(obj):
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def freeze(data):
    if set(data) != {"radii_kpc", "cases", "tolerance_dex", "minimum_spacing_kpc",
                     "log10_acceleration_covariance_dex2", "a0_m_s2", "error_multiplier"}:
        raise ValueError("Unexpected selection inputs")
    r = np.asarray(data["radii_kpc"],float)
    cov = np.asarray(data["log10_acceleration_covariance_dex2"],float)
    tol, spacing, a0, k = (data[key] for key in
        ("tolerance_dex","minimum_spacing_kpc","a0_m_s2","error_multiplier"))
    if (r.ndim!=1 or len(r)<6 or not np.isfinite(r).all() or r[0]<=0 or np.any(np.diff(r)<=0)
            or not np.isfinite([tol,spacing,a0,k]).all() or tol<0 or min(spacing,a0,k)<=0):
        raise ValueError("Invalid radii or design settings")
    if (cov.shape!=(len(r),)*2 or not np.isfinite(cov).all()
            or not np.allclose(cov,cov.T,rtol=1.e-12,atol=0.)):
        raise ValueError("Invalid covariance")
    np.linalg.cholesky(cov)
    cases = data["cases"]
    if not cases or any(set(c)!={"baryon_m_s2","qumond_m_s2"} for c in cases.values()):
        raise ValueError("Only baryons and QUMOND may enter selection")
    names = sorted(cases)
    bar,q = [np.array([cases[name][key] for name in names],float)
             for key in ("baryon_m_s2","qumond_m_s2")]
    if bar.shape!=q.shape or bar.shape!=(len(names),len(r)) or not np.isfinite([bar,q]).all():
        raise ValueError("Invalid field shapes or nonfinite entries")
    best = None
    counts = dict(candidates=0, resolved_spacing=0, positive=0, matched=0, common_sign=0)
    for stride in STRIDES:
        for a,b in combinations(contrast_weights(np.log10(r),stride)[0],2):
            if a[-1]>=b[0]:
                continue
            counts["candidates"] += 1
            idx = np.r_[a,b]
            if np.min(np.diff(r[idx])) < spacing:
                continue
            counts["resolved_spacing"] += 1
            g = bar[:,idx]
            if np.any(g<=0) or np.any(q[:,idx]<=0):
                continue
            counts["positive"] += 1
            if np.max(abs(np.log10(g[:,1]/g[:,4]))) > tol+1.e-14:
                continue
            counts["matched"] += 1
            pair = dict(inner_kpc=r[a].tolist(),outer_kpc=r[b].tolist())
            w = design(r,[pair],balance=True)[0,idx]
            sigma = float(np.sqrt(w @ cov[np.ix_(idx,idx)] @ w))
            simple = g*(.5+np.sqrt(.25+a0/g))
            offsets = np.log10(q[:,idx]/simple) @ w
            if not (np.all(offsets>1.e-13) or np.all(offsets< -1.e-13)):
                continue
            counts["common_sign"] += 1
            score = float(np.min(abs(offsets))/sigma)
            if best is None or score>best["score"]:
                best = dict(pair,stride=stride,indices=idx.tolist(),weights=w.tolist(),
                            sigma_dex=sigma,score=score,direction=int(np.sign(offsets[0])),
                            qumond_residual_dex=dict(zip(names,offsets.tolist())))
    return dict(selection_sha256=fingerprint(data),counts=counts,choice=best)


def compare(data, locked, family):
    if freeze(data)!=locked or family["lock_sha256"]!=fingerprint(locked):
        raise ValueError("Changed selection or wrong lock")
    choice = locked["choice"]
    if choice is None:
        raise ValueError("No signed pair to compare")
    cases = data["cases"]
    if not family["models"] or not family["provenance"].strip():
        raise ValueError("Missing halo predictions or provenance")
    idx = choice["indices"]
    w = np.array(choice["weights"])
    sign = choice["direction"]
    predictions = {}
    for name,model in family["models"].items():
        if set(model)!=set(cases):
            raise ValueError("Incomplete response scenarios")
        predictions[name] = {}
        for key,case in cases.items():
            total = np.asarray(model[key],float)
            if total.shape!=(len(data["radii_kpc"]),) or not np.isfinite(total).all() or np.any(total[idx]<=0):
                raise ValueError("Invalid halo total acceleration")
            g = np.asarray(case["baryon_m_s2"])[idx]
            simple = g*(.5+np.sqrt(.25+data["a0_m_s2"]/g))
            predictions[name][key] = float(w @ np.log10(total[idx]/simple))
    q = sign*np.array(list(choice["qumond_residual_dex"].values()))
    h = sign*np.array([x for row in predictions.values() for x in row.values()])
    width = data["error_multiplier"]*choice["sigma_dex"]
    gap = float(q.min()-h.max()-2*width)
    return dict(halo_residual_dex=predictions,half_width_dex=width,
                signed_clearance_dex=gap,passes_supplied_family=gap>1.e-13,
                intervals_overlap=bool(q.max()+width>=h.min()-width and h.max()+width>=q.min()-width),
                family_sha256=fingerprint(family),lock_sha256=fingerprint(locked),
                scope="Conditional on supplied profiles and covariance. Physical independence requires external verification.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--compare",nargs=2,type=Path,metavar=("LOCK","FAMILY"))
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    result = (compare(data,*(json.loads(p.read_text()) for p in args.compare))
              if args.compare else freeze(data))
    text = json.dumps(result,indent=2,allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(text+"\n")
