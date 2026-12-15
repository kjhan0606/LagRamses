"""Sensitivity of frozen opposite-side scores to smooth m=1 velocities at H I emitters."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from mhongoose_projection import (beam, beam_weights, CONFIGS, DIRECTIONS, RADII, SHAPE,
                                  contrast, put_los, write_csv)
from mhongoose_envelopes import FAMILIES, load
from mhongoose_odd import OBJECTS, path_to
from mhongoose_transfer import operator
from ngc1744_lopsided import SCALES


def basis(xy_arcsec, inc):
    """Two quadratures each for tangential and radial motion in three bands."""
    r2 = (xy_arcsec**2).sum(axis=1)[:, None]
    bands = r2 / (r2 + np.square(SCALES))
    bands[:, :-1] -= bands[:, 1:].copy()
    direction = np.divide(xy_arcsec, np.sqrt(r2), out=np.zeros_like(xy_arcsec, dtype=float),
                          where=r2 > 0.)
    a = direction[:, :, None] * direction[:, None, :]
    return np.sin(np.deg2rad(inc)) * bands[:, :, None, None] * a[:, None]


def loss(v, coherent):
    """Maximum absolute score change per unit amplitude bound for each component."""
    if coherent:
        v = v.sum(axis=0)
    return float(np.linalg.norm(v, axis=-1).sum())


def observe(base, galaxy, cfg, expected):
    src = path_to(base, galaxy)
    meta = json.loads((src/"sources.json").read_text())[galaxy]
    with np.load(src/f"{galaxy}_{cfg}_p3.npz") as data:
        xy, flux = data["gas_xy"].T, data["gas_msun"]
    k = meta["kpc_arcsec"]
    targets = (k*RADII)[:, None, None, None] * DIRECTIONS[None]
    other, = [x for x in CONFIGS if x != cfg]
    weights, valid = beam_weights(xy, flux, targets, beam(meta, other))
    # Replay a known projection to check coordinates, masks, and beam assignment.
    smooth = 80*np.sin(np.deg2rad(meta["inc_deg"]))*xy[:, 0]/np.sqrt((xy**2).sum(axis=1)+4)
    check = contrast(put_los(weights, valid, smooth), 1)
    np.testing.assert_allclose(check, expected, equal_nan=True, atol=1.e-10, rtol=1.e-10)
    los = weights @ basis(xy/k, meta["inc_deg"]).reshape(len(xy), -1)
    sums = los.reshape(*SHAPE, len(SCALES), 2, 2).sum(axis=1).mean(axis=1)
    return sums, valid.reshape(SHAPE).all(axis=(1, 2))


def sensitivity(base, out):
    proj = base/"mhongoose_projection_1752377/products"
    tr = base/"mhongoose_transfer_1752407/products"
    groups, models, values, missing, _, _, nulls = load(proj)
    if missing.any():
        raise ValueError("Expected all calibration checks to pass")
    with (tr/"transfer.csv").open() as file:
        summary = list(csv.DictReader(file))
    scores = json.loads((tr/"weights.json").read_text())
    families = {"nfw": FAMILIES["nominal"], "halo": FAMILIES["halo"],
                "joint": FAMILIES["halo"] + ["empirical"]}
    reports, details, responses = [], [], {}
    for row, score in zip(summary, scores, strict=True):
        if any(row[k] != v for k, v in score.items() if k != "fit"):
            raise ValueError("Mismatched frozen score")
        if (row["origin"], row["frame"], row["statistic"]) != ("p3", "both", "joint"):
            continue
        gal, family = row["galaxy"], row["control"]
        if row["fine_status"] != "held":
            if gal != "ESO302-014" or row["status"] != "no_common_triplets":
                raise ValueError("Unexpected coverage")
            continue
        fit = score["fit"]
        ring = np.asarray(fit["ring_sum_weights"])
        idx, w = fit["basis_indices"], np.asarray(fit["triplet_weights"])
        np.testing.assert_allclose(w @ operator()[idx], ring, atol=1.e-12)
        cut = fit["qumond_above_kms"]
        records = []
        for j, group in enumerate(groups):
            if group["galaxy"] != gal or group["origin"] != "p3":
                continue
            cfg = group["map"]
            key = gal, cfg
            if key not in responses:
                responses[key] = observe(base, gal, cfg, nulls[j])
            sums, valid = responses[key]
            if np.any(np.abs(ring[~valid]) > 1.e-12):
                raise ValueError("Missing response on an active aperture")
            v = np.tensordot(ring, sums, axes=1)
            coherent, split = loss(v, True), loss(v, False)
            if not (0 < coherent <= split+1.e-12 and split <= 2.+1.e-10):
                raise ArithmeticError("Impossible response bound")
            def append(model, frame, field):
                signal = field.reshape(18)[idx] @ w
                distance = float((signal-cut) * (1 if model == "qumond" else -1))
                if not distance > 0:
                    raise ValueError("Failed frozen decision")
                records.append(dict(galaxy=gal, control=family, map=cfg, mesh=group["mesh"],
                                    ml=group["ml"], frame=frame, model=model, clearance_kms=distance,
                                    coherent_response=coherent, bands_response=split,
                                    coherent_kms=distance/coherent, bands_kms=distance/split))
            for f, frame in enumerate(("raw", "relative")):
                for model in ["qumond"] + families[family]:
                    append(model, frame, values[j, f, models.index(model), 2])
            if family == "joint":
                append("smooth", "none", nulls[j])
        if len(records) != 2*(int(row["cases"]) + int(row["controls"])):
            raise ValueError("Missing model cases")
        safe = min(x["clearance_kms"] for x in records)
        np.testing.assert_allclose(safe, float(row["min_error_limit_kms"]), rtol=1.e-9)
        a, b = [min(records, key=lambda x: x[k]) for k in ("coherent_kms", "bands_kms")]
        reports.append(dict(galaxy=gal, control=family, clearance_kms=safe,
                            coherent_kms=a["coherent_kms"], coherent_model=a["model"],
                            bands_kms=b["bands_kms"], bands_model=b["model"],
                            bands_map=b["map"], bands_mesh=b["mesh"], bands_frame=b["frame"]))
        details.extend(records)
    if {(r["galaxy"], r["control"]) for r in reports} != {
            (gal, key) for gal in OBJECTS[:2] for key in families} or len(reports) != 6:
        raise ValueError("Incomplete robustness table")
    out.mkdir()
    write_csv(out/"limits.csv", reports)
    write_csv(out/"cases.csv", details)


if __name__ == "__main__":
    sensitivity(*map(Path, sys.argv[1:]))
