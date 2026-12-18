"""Check native ring speeds and recompute paired, fixed-halo contrasts."""
import csv
import json
from pathlib import Path

import numpy as np

from ddo52_fixed_field import LIGHT, PRIMARY, contrast, halo_predictions

mass = json.loads(LIGHT.read_text())["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
r = np.array(PRIMARY) * 10300 * np.pi / 648000
with open("paired.csv") as stream:
    prior = {(a["map"], int(a["R"]), int(a["Z"]), int(a["mesh"]), a["control"],
              float(a["stellar"]), float(a["concentration"])): a for a in csv.DictReader(stream)
             if a["nphi"] == "4096"}
if len(prior) != 456:
    raise ValueError("Missing paired reference")
out = []
for n in (128, 256, 512):
    rows = json.loads(Path(f"native{n}.json").read_text())
    if len(rows) != 16:
        raise ValueError("Missing forces")
    for field in ("Newton", "QUMOND"):
        for ref in ("sparse", "matched", "uniform"):
            changes = [a[ref] for a in rows if a["field"] == field]
            speed = np.max(np.abs([v["speed_ratio_minus_one"] for v in changes]))
            shape = np.max(np.abs([v["contrast_difference_dex"] for v in changes]))
            print(n, field, ref, "max abs relative speed, contrast dex", speed, shape)
            if ref == "sparse" and not max(speed, shape) < 1e-6:
                raise ValueError("Discrepant AMR solutions")
    for newton, qumond in zip(rows[::2], rows[1::2], strict=True):
        key = newton["map"], newton["radius"], newton["height"], n
        for a, model in ((newton, "Newton"), (qumond, "QUMOND")):
            if (a["map"], a["radius"], a["height"], n) != key or a["field"] != model:
                raise ValueError("Unmatched fields")
        b, q = [(np.array(a["speed_kms"]) * 1000)**2 / (r * 3.0856775814913673e19) for a in (newton, qumond)]
        Q = contrast(r, q)
        np.testing.assert_allclose(Q, qumond["contrast_dex"], atol=1e-13, rtol=0)
        predictions = {("rar", 0., 0.): contrast(r, b / (-np.expm1(-np.sqrt(b / 1.2e-10))))}
        _, halos, _ = halo_predictions(r, np.arange(3), mass, b, key[0])
        for h in halos:
            for family, col in (("nfw", "primary_contrast_dex"), ("dc14", "dc14_primary_contrast_dex")):
                predictions[family, h["stellar_offset_dex"], h["concentration_offset_dex"]] = h[col]
        for ident, control in predictions.items():
            old = prior.pop((*key, *ident))
            out.append((*key, *ident, Q-control, float(old["amr"]), float(old["matched"]), float(old["full"])))
if prior:
    raise ValueError("Unpaired references")
with open("native_pairs.csv", "x") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow("map R Z mesh control stellar concentration native sparse matched full".split())
    writer.writerows(out)
for family in ("rar", "nfw", "dc14"):
    for n in (128, 256, 512):
        x, s, m, u = np.array([a[-4:] for a in out if a[4] == family and a[3] == n]).T
        np.testing.assert_allclose(x, s, atol=1e-6, rtol=0)
        print(family, n, len(x), "range", min(x), max(x), "max solver, mesh, source differences",
              max(abs(x-s)), max(abs(x-m)), max(abs(m-u)))
