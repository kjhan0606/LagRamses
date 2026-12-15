"""Transfer frozen sky scores to nominal photometry on fine and wide grids.

Run with sky, baseline and centre-grid products directories. No observed velocities.
The four nominal centre cases do not cover sky-by-resolution interactions.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ngc1744_centres import CASES
from ngc1744_sky_margin import MORPHS, FRAMES, aperture


def index(rows, ray=False):
    table = {}
    for row in rows:
        key = (row["morphology"], aperture(row))
        if ray:
            key += (row["scenario"],row["frame"])
        else:
            if row["control"]!="nfw" or float(row["sigma_kms"]) or float(row["radial_kms"]):
                raise ValueError("Expected cold NFW comparison")
            key += (row["case"],)
        if key in table:
            raise ValueError("Duplicate grid row")
        table[key] = row
    return table


def evaluate(report, rays, grids, *, unrestricted=False):
    if set(grids)!={"fine","wide"}:
        raise ValueError("Incomplete grid test")
    if unrestricted:
        if "required_frames" in report or "tolerance_dex" in report:
            raise ValueError("Cannot drop matching from a restricted score")
        tolerance = None
    else:
        if report["required_frames"]!=list(FRAMES):
            raise ValueError("Incomplete frame test")
        tolerance = report["tolerance_dex"]
        if tolerance not in (.03,.05):
            raise ValueError("Unexpected matching tolerance")
    result = {}
    for morph in MORPHS:
        fit = report[morph]
        if fit["rotation"]["status"]!="conditional":
            result[morph] = dict(status="no_oriented_score")
            continue
        keys = [(morph,tuple(t)) for t in fit["triplets_kpc"]]
        w = np.asarray(fit["triplet_weights"])
        cut = fit["qumond_above_kms"]
        if not keys or len(set(keys))!=len(keys) or w.shape!=(len(keys),) or not np.isfinite([*w,cut]).all():
            raise ValueError("Invalid frozen score")
        rows = []
        for grid,table in grids.items():
            for case in CASES:
                raw = [rays[k+(grid+"_"+case,f)]["max_ray_mismatch_dex"] for k in keys for f in FRAMES]
                worst = None if "" in raw else max(map(float,raw))
                if any(x!="" and (not np.isfinite(float(x)) or float(x)<0) for x in raw):
                    raise ValueError("Invalid mismatch")
                selected = [table[k+(case,)] for k in keys]
                for model,direction in (("qumond",1),("control",-1)):
                    row = dict(grid=grid,case=case,model="qumond" if direction==1 else "nfw",
                               max_mismatch_dex=worst,status="unmatched")
                    rows.append(row)
                    if not unrestricted and (worst is None or worst>tolerance):
                        continue
                    values = [[r[model+s] for r in selected] for s in ("_smoothed_los_kms","_side_difference_kms")]
                    if any("" in v for v in values):
                        row["status"] = "missing_projection"
                        continue
                    bends,sides = np.asarray(values,float)
                    clearance = float(direction*(w@bends-cut))
                    side = float(sides.mean())
                    if not np.isfinite([clearance,side]).all():
                        raise ValueError("Nonfinite projection")
                    row.update(clearance_kms=clearance,side_difference_kms=side,
                               status="rotation_lost" if side<=0 else
                               "threshold_lost" if clearance<=0 else "preserved")
        ok = all(r["status"]=="preserved" for r in rows)
        summary = dict(status="preserved" if ok else "abstain",rows=rows)
        if ok:
            summary["joint_strict_limit_kms"] = min(fit["rotation"]["joint_strict_limit_kms"],
                min(min(r["clearance_kms"],r["side_difference_kms"]/2) for r in rows))
        result[morph] = summary
    return result


def transfer(sky, baseline, grid, *, include_unrestricted=False):
    def read(path,ray=False):
        with path.open(newline="") as stream:
            return index(csv.DictReader(stream),ray)
    # Require identical nominal predictions and matches before transferring.
    rays = read(grid/"ray_terms.csv",True)
    original = read(sky/"ray_terms.csv",True)
    nominal = read(sky/"harmonic_zero/beam_cases.csv")
    if len(nominal)!=72 or nominal!=read(baseline/"beam_cases.csv"):
        raise ValueError("Changed nominal projected predictions")
    for (m,t,c) in nominal:
        for f in FRAMES:
            ref = original[m,t,"harmonic_zero_"+c,f]
            if rays[m,t,"base_"+c,f]["max_ray_mismatch_dex"]!=ref["max_ray_mismatch_dex"]:
                raise ValueError("Changed nominal baryon match")
    tables = {g:read(grid/g/"beam_cases.csv") for g in ("fine","wide")}
    reports = json.loads((sky/"los_equal_gbar.json").read_text())
    if set(reports)!={"0.03","0.05"} or any(float(t)!=v["tolerance_dex"] for t,v in reports.items()):
        raise ValueError("Missing or inconsistent tolerances")
    out = {t:evaluate(v,rays,tables) for t,v in reports.items()}
    if include_unrestricted:
        full = json.loads((sky/"los_margin.json").read_text())
        if any(v["scenarios"]!=full["scenarios"] or v["radii_kpc"]!=full["radii_kpc"]
               for v in reports.values()):
            raise ValueError("Different photometric inputs or radii")
        out["unrestricted"] = evaluate(full,rays,tables,unrestricted=True)
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-unrestricted",action="store_true",
                        help="Also transfer the separately optimized score without a baryon cut")
    for name in ("sky","baseline","grid"):
        parser.add_argument(name,type=Path)
    print(json.dumps(transfer(**vars(parser.parse_args())),indent=2,allow_nan=False))
