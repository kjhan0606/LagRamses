"""Paired change in the predicted model gap when replacing the H I mass map."""
import argparse
import csv
import json
import math
from pathlib import Path

from ddo52_fixed_field import sha256, write_csv

KEYS = ("morphology","control","middle_kpc","sigma_kms","radial_kms")
METRICS = ("accel_m_s2","centered_accel_m_s2","los_kms")


def read_pair_member(path, config):
    meta = json.loads(path.with_suffix(".json").read_text())
    if sha256(path) != meta["transfer_sha256"]:
        raise ValueError("Changed transfer table")
    pair = meta["gas_pair"]
    if (pair["gravity_config"],pair["tracer_config"],pair["target_config"]) != (config,"r00_t00","r10_t00"):
        raise ValueError("Wrong source or beam configuration")
    rows = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[k] for k in KEYS)
            if key in rows or row["gravity_config"] != config or row["tracer_config"] != "r00_t00":
                raise ValueError("Duplicate or mislabelled transfer row")
            rows[key] = row
    return pair, rows


def compare(fine, coarse):
    a,x = read_pair_member(fine,"r00_t00")
    b,y = read_pair_member(coarse,"r10_t00")
    if (not x or x.keys()!=y.keys() or a["map_sha256"]["r00_t00.npz"]!=b["map_sha256"]["r00_t00.npz"]
            or any(a[k]!=b[k] for k in ("fixed","field","beam_sha256"))):
        raise ValueError("Unmatched prediction pair")
    for key,row in x.items():
        out = dict(zip(KEYS,key))
        for label,meta in (("fine",a),("coarse",b)):
            out[label+"_gas_msun"] = meta["gas_mass_msun"]
        for metric in METRICS:
            field = "smoothed_gap_"+metric
            values = [float(r[field]) if r[field] else None for r in (row,y[key])]
            if any(v is not None and not math.isfinite(v) for v in values):
                raise ValueError("Nonfinite gap")
            u,v = values
            out["fine_"+field],out["coarse_"+field] = values
            out["delta_"+field] = None if None in values else v-u
            out["same_nonzero_sign_"+metric] = None if None in values else (u>0 and v>0 or u<0 and v<0)
        yield out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fine","coarse","output"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    write_csv(args.output,list(compare(args.fine,args.coarse)))
