#!/usr/bin/env python3
"""Compare fixed DDO 154 QUMOND with a held-out spherical NFW reference."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ddo154_compare_baryon_sources import NEWTONIAN, read_run
from ngc2403_cpu512_radial_holdout import M_PER_KPC, fit_nfw, nfw_curve, velocity_summary


H0 = 67.36
V200_GRID = np.arange(8, 140.125, 0.125)
C200_GRID = np.arange(2, 40.1, 0.1)
RADII_PER_OBSERVATION = {"Iorio2017": 23, "SPARC": 10, "Carignan_Beaulieu_1989_paired_SPARC": 10}


def scores(predicted, observed, error):
    residual_dex = 2 * np.log10(predicted / observed)
    return velocity_summary(predicted, observed, error) | {
        "rms_log10_acceleration_residual_dex": float(np.sqrt(np.mean(residual_dex**2))),
        "signed_mean_log10_acceleration_residual_dex": float(residual_dex.mean()),
    }


def holdout(label, entries):
    radius = np.asarray([r for r, _ in entries])
    observed = np.asarray([row[0] for _, row in entries])
    error = np.asarray([row[1] for _, row in entries])
    forces = {model: np.asarray([row[2][model] for _, row in entries])
              for model in entries[0][1][2]}
    if label not in RADII_PER_OBSERVATION or len(radius) != RADII_PER_OBSERVATION[label]:
        raise ValueError(f"Unexpected number of radii in {label}: {len(radius)}")
    if not np.all(np.diff(radius) > 0):
        raise ValueError(f"Unexpected radii ordering in {label}")
    vbar2 = forces.pop(NEWTONIAN)**2
    nfw = np.full(len(radius), np.nan)
    folds, rows = [], []
    for block, held in enumerate(np.array_split(np.arange(len(radius)), 3), start=1):
        train = np.ones(len(radius), dtype=bool)
        train[held] = False
        v200, c200, chi2 = fit_nfw(radius[train], vbar2[train], observed[train], error[train],
                                  v200_grid=V200_GRID, c200_grid=C200_GRID, h0=H0)
        nfw[held] = nfw_curve(radius[held], vbar2[held], v200, c200, h0=H0)
        tested = forces | {"nfw_plus_baryons": nfw}
        folds.append({
            "fold": block, "heldout_radius_kpc": [float(radius[held[0]]), float(radius[held[-1]])],
            "training_points": int(train.sum()), "heldout_points": len(held),
            "v200_km_s": v200, "c200": c200, "training_diagonal_chi2": chi2,
            "fit_at_grid_edge": v200 in (V200_GRID[0], V200_GRID[-1]) or c200 in (C200_GRID[0], C200_GRID[-1]),
            "holdout_scores": {name: scores(v[held], observed[held], error[held]) for name, v in tested.items()},
        })
        for j in held:
            factor = 1e6 / (radius[j] * M_PER_KPC)
            for model, velocity in tested.items():
                rows.append({
                    "observation": label, "heldout_fold": block, "model": model, "radius_kpc": radius[j],
                    "vobs_km_s": observed[j], "vobs_error_km_s": error[j], "vmodel_km_s": velocity[j],
                    "gbar_m_s2": vbar2[j] * factor, "gobs_m_s2": observed[j]**2 * factor,
                    "gmodel_m_s2": velocity[j]**2 * factor,
                    "log10_acceleration_residual_dex": 2 * np.log10(velocity[j] / observed[j]),
                })
    return rows, {
        "folds": folds,
        "pooled_within_observation": {name: scores(v, observed, error)
                                      for name, v in (forces | {"nfw_plus_baryons": nfw}).items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Completed two- or six-case DDO 154 force result")
    parser.add_argument("output", type=Path, help="New directory for held-out rows and fit summary")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    setup, source, curves, digests = read_run(args.run, require_external=False)
    by_observation = {}
    for (label, radius), entry in curves.items():
        by_observation.setdefault(label, []).append((radius, entry))
    if not {"Iorio2017", "SPARC"} <= by_observation.keys():
        raise ValueError("Expected both Iorio and SPARC inputs")

    rows, groups = [], {}
    for label, entries in by_observation.items():
        contained, groups[label] = holdout(label, sorted(entries, key=lambda entry: entry[0]))
        rows.extend(contained)
    summary = {
        "scope": "Fixed baryons and analytic spherical NFW with within-curve radial holdouts. Separate scores per observation.",
        "conditions": "Nominal distance and inclinations. Diagonal velocity weights, no independent halo prior or covariance model.",
        "qumond": "Fixed radial force-equivalent speeds. In-plane external fields can cause noncircular motion.",
        "run": str(args.run.resolve()), "grid": setup[0], "baryon_source": source, "external_fields_cgs": setup[1],
        "inputs_sha256": {name: digests[name] for name in
                          ("analysis.json", "rotation_curves.csv", "external_force_response.csv", "source_contract.json")
                          if name in digests},
        "h0_km_s_Mpc": H0, "v200_sampling": V200_GRID[[0, -1]].tolist() + [len(V200_GRID)],
        "c200_sampling": C200_GRID[[0, -1]].tolist() + [len(C200_GRID)], "observations": groups,
    }
    args.output.mkdir()
    with (args.output / "heldout.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
