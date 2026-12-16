"""Prediction-only three-ring separation with additive calibration and slope freedom."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

RADII = np.array([40., 72., 104.])
MODELS = ("qumond", "nfw", "dc14")


def profiles(paths):
    records = {}
    for path in paths:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                model = row["model"]
                if model not in MODELS:
                    continue
                case = (row["origin"], row["geometry"], int(row["mesh"]),
                        float(row["co_factor"]), float(row.get("box_kpc", 64.)),
                        float(row["stellar_relation_offset_dex"]),
                        float(row["concentration_offset_dex"]))
                speed = np.array([float(row[f"speed_{int(r)}_kms"]) for r in RADII])
                if not np.isfinite(speed).all() or np.any(speed <= 0):
                    raise ValueError(f"Undefined ring speed in {case}")
                bend = speed[1] - np.interp(RADII[1], RADII[[0, 2]], speed[[0, 2]])
                np.testing.assert_allclose(bend, float(row["bend_kms"]), rtol=1.e-11, atol=1.e-11)
                identity = model, case
                if identity in records:
                    np.testing.assert_allclose(speed, records[identity], rtol=1.e-11, atol=1.e-11)
                records[identity] = speed
    return records


def margin(q, h, cancel):
    gaps = (q[:, None] - h).reshape(-1, len(RADII))
    # Optimize q-h separation at unit L1 weight. This norm
    # bounds the impact of a uniform per-ring additive error.
    A = np.column_stack((-gaps, gaps, np.ones(len(gaps))))
    A = np.vstack((A, [1., 1., 1., 1., 1., 1., 0.]))
    b = np.r_[np.zeros(len(gaps)), 1.]
    constraints = None
    if cancel:
        design = np.stack(cancel)
        constraints = np.column_stack((design, -design, np.zeros(len(design))))
    fit = linprog([0., 0., 0., 0., 0., 0., -1.], A_ub=A, b_ub=b,
                  A_eq=constraints, b_eq=np.zeros(len(cancel)) if cancel else None,
                  bounds=[(0., None)]*6 + [(None, None)], method="highs")
    if not fit.success:
        raise RuntimeError(fit.message)
    weights = fit.x[:3] - fit.x[3:6]
    if np.linalg.norm(weights, 1) > 1. + 1.e-9:
        raise ValueError("The contrast exceeds the registered error norm")
    for vector in cancel:
        np.testing.assert_allclose(vector @ weights, 0., rtol=0, atol=1.e-9)
    lower = float(np.min(gaps @ weights))
    np.testing.assert_allclose(lower, fit.x[-1], atol=1.e-9, rtol=1.e-9)
    if lower <= 1.e-9:
        return dict(gap_kms=0., weights=[0., 0., 0.], ring_error_budget_kms=0.)
    return dict(gap_kms=lower, weights=weights.tolist(), ring_error_budget_kms=lower/2.)


def analyze(records):
    geometries = sorted({case[:2] for _, case in records})
    result = []
    offset = np.ones_like(RADII)
    slope = (RADII-RADII.mean())/np.ptp(RADII)
    for geometry in (None, *geometries):
        family = {
            model: np.array([speed for (key, case), speed in records.items()
                             if key == model and (geometry is None or case[:2] == geometry)])
            for model in MODELS
        }
        if any(not len(values) for values in family.values()):
            raise ValueError(f"Missing model family for {geometry}")
        halos = {model: family[model] for model in MODELS[1:]}
        halos["combined"] = np.concatenate(list(halos.values()))
        for name, halo in halos.items():
            result.append(dict(geometry=geometry, model=name, n_qumond=len(family["qumond"]),
                               n_halo=len(halo),
                               absolute=margin(family["qumond"], halo, []),
                               remove_offset=margin(family["qumond"], halo, [offset]),
                               remove_offset_and_slope=margin(family["qumond"], halo, [offset, slope])))
    return dict(radii_arcsec=RADII.tolist(), family_rows=len(records),
                uncertainty="Finite archived force-equivalent speed families. No observed velocities or noise model.",
                results=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs="+", type=Path)
    args = parser.parse_args()
    print(json.dumps(analyze(profiles(args.tables)), indent=2, allow_nan=False))
