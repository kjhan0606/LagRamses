"""Paired change in the predicted model gap when replacing the H I mass map."""
import argparse
import csv
import json
import math
from pathlib import Path

from ddo52_fixed_field import sha256, write_csv

KEYS = ("morphology","control","middle_kpc","sigma_kms","radial_kms")
METRICS = ("accel_m_s2","centered_accel_m_s2","los_kms")


def read_pair_member(path, config, normalization):
    meta = json.loads(path.with_suffix(".json").read_text())
    if sha256(path) != meta["transfer_sha256"]:
        raise ValueError("Changed transfer table")
    pair = meta["gas_pair"]
    if (pair["gravity_config"],pair["tracer_config"],pair["target_config"]) != (config,"r00_t00","r10_t00"):
        raise ValueError("Wrong source or beam configuration")
    if pair.get("mass_config",config) != normalization or not 0 < pair["gas_mass_msun"] < math.inf:
        raise ValueError("Wrong gas normalization")
    rows = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[k] for k in KEYS)
            if row.get("mass_config", config) != normalization:
                raise ValueError("Mislabelled mass reference")
            if key in rows or row["gravity_config"] != config or row["tracer_config"] != "r00_t00":
                raise ValueError("Duplicate or mislabelled transfer row")
            rows[key] = row
    return pair, rows


def compare(fine, coarse, crossed=None):
    """Crossed tables ordered by spatial map, fine shape first."""
    f,c = "r00_t00","r10_t00"
    a,x = read_pair_member(fine,f,f)
    b,y = read_pair_member(coarse,c,c)
    if (not x or x.keys()!=y.keys() or a["map_sha256"]["r00_t00.npz"]!=b["map_sha256"]["r00_t00.npz"]
            or any(a[k]!=b[k] for k in ("fixed","field","beam_sha256"))):
        raise ValueError("Unmatched prediction pair")
    tables = [x,y]
    if crossed is not None:
        fc,cf = crossed
        for path,shape,norm,target in ((fc,f,c,b),(cf,c,f,a)):
            member,table = read_pair_member(path,shape,norm)
            if (table.keys()!=x.keys() or member["map_sha256"]!=b["map_sha256"]
                    or not math.isclose(member["gas_mass_msun"],target["gas_mass_msun"],rel_tol=1e-11)
                    or any(member[k]!=a[k] for k in ("fixed","field","beam_sha256"))):
                raise ValueError("Unmatched crossed prediction")
            tables.append(table)
    for key,row in x.items():
        out = dict(zip(KEYS,key))
        for label,meta in (("fine",a),("coarse",b)):
            out[label+"_gas_msun"] = meta["gas_mass_msun"]
        for metric in METRICS:
            field = "smoothed_gap_"+metric
            values = [float(t[key][field]) if t[key][field] else None for t in tables]
            if any(v is not None and not math.isfinite(v) for v in values):
                raise ValueError("Nonfinite gap")
            u,v = values[:2]
            out["fine_"+field],out["coarse_"+field] = u,v
            if crossed is not None:
                p,q = values[2:]
                out["fine_shape_coarse_mass_"+field] = p
                out["coarse_shape_fine_mass_"+field] = q
                # Baseline-coded effects. Their sum including interaction equals v-u.
                out["shape_at_fine_mass_"+field] = None if None in (u,q) else q-u
                out["mass_at_fine_shape_"+field] = None if None in (u,p) else p-u
                out["interaction_"+field] = None if None in values else (v-p)-(q-u)
            out["delta_"+field] = None if None in values else v-u
            out["same_nonzero_sign_"+metric] = None if None in values else (u>0 and v>0 or u<0 and v<0)
        yield out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fine","coarse","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--crossed",nargs=2,type=Path,metavar=("FINE_SHAPE_COARSE_MASS","COARSE_SHAPE_FINE_MASS"))
    args = parser.parse_args()
    write_csv(args.output,list(compare(args.fine,args.coarse,args.crossed)))
