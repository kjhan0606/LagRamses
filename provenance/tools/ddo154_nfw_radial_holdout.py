#!/usr/bin/env python3
"""Compare fixed DDO 154 QUMOND with a held-out spherical NFW reference."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ddo154_compare_baryon_sources import ISOLATED, NEWTONIAN, read_run
from ngc2403_cpu512_radial_holdout import M_PER_KPC, fit_nfw, nfw_curve, sha256, velocity_summary
from ngc2403_radial_contrast import contrast_weights


H0 = 67.36
V200_GRID = np.arange(8, 140.125, 0.125)
C200_GRID = np.arange(2, 40.1, 0.1)
RADII_PER_OBSERVATION = {"Iorio2017": 23, "SPARC": 10, "Carignan_Beaulieu_1989_paired_SPARC": 10}
RESULTS = Path(__file__).resolve().parents[1] / "results"


def scores(predicted, observed, error):
    residual_dex = 2 * np.log10(predicted / observed)
    return velocity_summary(predicted, observed, error) | {
        "rms_log10_acceleration_residual_dex": float(np.sqrt(np.mean(residual_dex**2))),
        "signed_mean_log10_acceleration_residual_dex": float(residual_dex.mean()),
    }


def curve_arrays(label, entries):
    radius = np.asarray([r for r, _ in entries])
    observed = np.asarray([row[0] for _, row in entries])
    error = np.asarray([row[1] for _, row in entries])
    forces = {model: np.asarray([row[2][model] for _, row in entries])
              for model in entries[0][1][2]}
    if label not in RADII_PER_OBSERVATION or len(radius) != RADII_PER_OBSERVATION[label]:
        raise ValueError(f"Unexpected number of radii in {label}: {len(radius)}")
    if not np.all(np.diff(radius) > 0):
        raise ValueError(f"Unexpected radii ordering in {label}")
    return radius, observed, error, forces


def holdout(label, entries):
    radius, observed, error, forces = curve_arrays(label, entries)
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


def feature_holdout(observations):
    """Use one halo fitted outside the full feature window for all three contrasts."""
    from ddo154_hi_force import KPC_PER_ARCSEC

    original_radii = np.array([120, 240, 360]) * KPC_PER_ARCSEC
    triplets = {
        "Iorio2017": original_radii,
        "SPARC": np.array([1.97, 3.95, 5.92]),
        "Carignan_Beaulieu_1989_paired_SPARC": original_radii,
    }
    if not triplets.keys() <= observations.keys():
        raise ValueError("Feature holdout requires Iorio and both SPARC radius conventions")
    # Use the union of the two conventions so that the same training set
    # excludes the full feature in both physical coordinate choices.
    lower = min(radii[0] for radii in triplets.values())
    upper = max(radii[-1] for radii in triplets.values())
    radius, observed, sigma, forces = curve_arrays("Iorio2017", observations["Iorio2017"])
    inner = radius < lower - 1e-8
    outer = radius > upper + 1e-8
    train = inner | outer
    if not inner.any() or not outer.any() or train.sum() < 3:
        raise ValueError("Iorio training radii must bracket the excluded feature window")
    training_radii = radius[train]
    v200, c200, chi2 = fit_nfw(
        training_radii, forces[NEWTONIAN][train]**2, observed[train], sigma[train],
        v200_grid=V200_GRID, c200_grid=C200_GRID, h0=H0,
    )

    results = {}
    for label, requested in triplets.items():
        radius, observed, sigma, forces = curve_arrays(label, observations[label])
        matches = np.isclose(radius[:, None], requested, rtol=0, atol=1e-8)
        if not np.all(matches.sum(axis=0) == 1):
            raise ValueError(f"The fixed feature triplet is unavailable for {label}")
        keep = np.argmax(matches, axis=0)
        radius, observed, sigma = radius[keep], observed[keep], sigma[keep]
        speeds = {model: values[keep] for model, values in forces.items()}
        speeds["nfw_plus_baryons"] = nfw_curve(radius, speeds[NEWTONIAN]**2, v200, c200, h0=H0)
        speeds["observed"] = observed
        log_radius = np.log10(radius)
        _, weights = contrast_weights(log_radius, 1)
        weights = weights[0]
        contrast = {
            model: float(weights @ (2 * np.log10(velocity) - log_radius))
            for model, velocity in speeds.items()
        }
        results[label] = {
            "radius_kpc": radius.tolist(),
            "contrast_weights": weights.tolist(),
            "speeds_km_s": {model: velocity.tolist() for model, velocity in speeds.items()},
            "observed_speed_errors_km_s": sigma.tolist(),
            "observed_diagonal_contrast_error_dex": float(np.linalg.norm(weights * 2 * sigma / (observed * np.log(10)))),
            "contrast_dex": contrast,
            "contrast_residual_model_minus_observed_dex": {
                model: value - contrast["observed"] for model, value in contrast.items() if model != "observed"
            },
            "qumond_minus_nfw_contrast_dex": contrast[ISOLATED] - contrast["nfw_plus_baryons"],
        }
    return {
        "training_observation": "Iorio2017",
        "excluded_interval_kpc": [lower, upper],
        "training_radius_kpc": training_radii.tolist(),
        "nfw_v200_km_s": v200,
        "nfw_c200": c200,
        "training_diagonal_chi2": chi2,
        "fit_at_grid_edge": v200 in (V200_GRID[0], V200_GRID[-1]) or c200 in (C200_GRID[0], C200_GRID[-1]),
        "observations": results,
    }


def compare_reductions(feature, source, observed_manifest):
    uncertainty_file = RESULTS / "ddo154_feature_uncertainty_20261203/summary.json"
    things_file = RESULTS / "ddo154_things_feature_20261203/summary.json"
    archived = json.loads(uncertainty_file.read_text())
    things = json.loads(things_file.read_text())
    uncertainty_hash = sha256(uncertainty_file)
    archived_hashes = archived["inputs_sha256"]
    run_hashes = {name: digest for digest, name in (row.split() for row in observed_manifest.read_text().splitlines())}
    if (source["distance_mpc"] != archived["distance_mpc"]
            or things["inputs_sha256"][uncertainty_file.name] != uncertainty_hash
            or run_hashes.get("MassModels_Lelli2016c.mrt") != archived_hashes["sparc"]
            or run_hashes.get("cb1989_table6.csv") != archived_hashes["original_angles"]
            or run_hashes.get("ddo154_onlinetab.txt") != archived_hashes["iorio"]):
        raise ValueError("The compiled run and the feature archives must use the same observation inputs and distance")

    results = {}
    for convention, label in (("catalogue", "SPARC"), ("original_angles", "Carignan_Beaulieu_1989_paired_SPARC")):
        predicted = feature["observations"][label]
        reductions = archived["observational_contrasts"][convention] | {
            "THINGS": things["feature_contrasts"][convention]["THINGS"],
        }
        for data in reductions.values():
            if not np.allclose(data["radius_kpc"], predicted["radius_kpc"], rtol=0, atol=1e-8):
                raise ValueError(f"Mismatched force and observation radii for {convention}")
        native_observations = {"SPARC": predicted}
        if convention == "original_angles":
            native_observations["Iorio"] = feature["observations"]["Iorio2017"]
        for tracer, native in native_observations.items():
            if not np.allclose(reductions[tracer]["sampled_speed_km_s"], native["speeds_km_s"]["observed"],
                               rtol=0, atol=1e-10):
                raise ValueError(f"Archived {tracer} speeds disagree with the output at {convention} radii")

        model = {name: value for name, value in predicted["contrast_dex"].items() if name != "observed"}
        comparisons = {}
        for tracer, data in reductions.items():
            low, high = data["ringwise_error_box_dex"]
            comparisons[tracer] = data | {
                "contrast_residual_model_minus_observed_dex": {
                    name: value - data["contrast_dex"] for name, value in model.items()
                },
                "contrast_residual_ringwise_error_box_dex": {
                    name: [value - high, value - low] for name, value in model.items()
                },
            }
        results[convention] = {"radius_kpc": predicted["radius_kpc"], "model_contrast_dex": model,
                               "observations": comparisons}
    return {
        "input_archives_sha256": {uncertainty_file.parent.name: uncertainty_hash, things_file.parent.name: sha256(things_file)},
        "radius_conventions": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Completed two- or six-case DDO 154 force result")
    parser.add_argument("output", type=Path, help="New directory for held-out rows and fit summary")
    parser.add_argument("--feature", action="store_true", help="Also score the preselected positive baryonic feature")
    parser.add_argument("--compare-reductions", action="store_true",
                        help="Score the feature on both radius grids against archived SPARC, Iorio, and THINGS")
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
        entries.sort(key=lambda entry: entry[0])
        contained, groups[label] = holdout(label, entries)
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
    if args.feature or args.compare_reductions:
        summary["feature_holdout"] = feature_holdout(by_observation)
    if args.compare_reductions:
        summary["feature_holdout"]["matched_reductions"] = compare_reductions(
            summary["feature_holdout"], source, args.run / "observations.sha256"
        )
    args.output.mkdir()
    with (args.output / "heldout.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
