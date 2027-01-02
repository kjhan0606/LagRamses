"""Join two independently archived Grammar tables without interpolating radii."""
import csv
import json
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
g = json.loads((root / "gravity.json").read_text())
profiles = {}
for site, record in g["sites"].items():
    for tag, frame in [("new_peak", "peak_z29"), ("previous_position", "fixed_z29")]:
        if tag == "previous_position" and record["separation_kpc"] == 0:
            if record[frame] != record["peak_z29"]:
                raise ValueError("Two profiles at the same centre disagree")
            continue
        for ring in record[frame]:
            key = site, tag, ring["r_kpc"]
            if key in profiles:
                raise ValueError(key)
            profiles[key] = ring
if len(profiles) != g["counts_z29"]["rings"]:
    raise ValueError("Incomplete gravity table")
extra = ["bg_si", "relative_si", "opposed_fraction", "vr_pec_over_HR"]
source = root.parent.parent / "g451_q29_kinematics_1924009/measured/resolved.csv"
with source.open() as stream:
    rows = csv.DictReader(stream)
    out = csv.DictWriter(sys.stdout, fieldnames=rows.fieldnames + extra, lineterminator="\n")
    out.writeheader()
    for row in rows:
        key = row["site"], row["centre"], float(row["radius_kpc"])
        ring = profiles.pop(key)
        for field, original in [("pec_si", "median_inward_m_s2"),
                                ("vr_pec_kms", "vr_pec_kms"),
                                ("vr_proper_kms", "vr_proper_kms")]:
            if float(row[original]) != ring[field]:
                raise ValueError((key, field))
        out.writerow({**row, **{k: ring[k] for k in extra}})
if profiles:
    raise ValueError("Missing kinematic rows")
