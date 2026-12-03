"""Fit the NGC 7793 NFW halo inside 210 arcsec and test its outer prediction."""

import argparse
import json
from pathlib import Path

import numpy as np

from ngc2403_cpu512_radial_holdout import (
    C200_GRID, H0, M_PER_KPC, V200_GRID, nfw_curve, nfw_grid_scores, sha256, velocity_summary,
)


CROSSWALK = Path(__file__).resolve().parents[1] / "results/ngc7793_rotation_provenance_20261202/summary.json"
H_ALPHA = "Dicaire2008_T3_Halpha_36cm"
TRAIN_LIMIT_ARCSEC = 210
TEST_MIN_ARCSEC = 240
TRAIN_DELTA_CHI2 = (2.30, 6.18)


def read_inputs(report_dir):
    field_file = report_dir / "compiled_fields.csv"
    manifest = report_dir / "result.sha256"
    hashes = {name: digest for digest, name in (line.split() for line in manifest.read_text().splitlines())}
    if not (report_dir / "COMPLETE").is_file() or sha256(field_file) != hashes[field_file.name]:
        raise ValueError("Expected a completed fixed-source result with a verified force table")
    fields = np.genfromtxt(field_file, delimiter=",", names=True)
    crosswalk = json.loads(CROSSWALK.read_text())
    matched = [row for row in crosswalk["crosswalk"] if row["used_in_compiled_pilot"]]
    matched.sort(key=lambda row: row["sparc_radius_kpc"])
    radius = fields["radius_kpc"]
    angles = np.asarray([row["primary_radius_arcsec"] for row in matched])
    if (len(matched) != 25 or not np.array_equal(radius, [row["sparc_radius_kpc"] for row in matched])
            or np.any(np.diff(angles) <= 0) or crosswalk["distance_mpc"] != 3.61):
        raise ValueError("The force-table radii disagree with the observational crosswalk")
    vbar2 = fields["compiled_gbar_m_s2"] * radius * M_PER_KPC / 1e6
    vqumond2 = fields["compiled_gq_m_s2"] * radius * M_PER_KPC / 1e6
    if not np.all(np.isfinite(vbar2) & np.isfinite(vqumond2) & (vbar2 > 0) & (vqumond2 > 0)):
        raise ValueError("Expected positive finite accelerations for both gravity models")
    return radius, angles, vbar2, np.sqrt(vqumond2), matched, crosswalk, {
        field_file.name: hashes[field_file.name], manifest.name: sha256(manifest), "rotation_crosswalk": sha256(CROSSWALK),
    }


def outer_summary(predicted, observed, errors):
    stats = velocity_summary(predicted, observed, errors)
    return {
        "rms_km_s": stats["rms_km_s"],
        "mean_residual_km_s": stats["mean_residual_km_s"],
        "rms_log_acceleration_dex": float(np.sqrt(np.mean((2 * np.log10(predicted / observed))**2))),
        "speed_drop_240_to_420_arcsec_km_s": float(predicted[0] - predicted[-1]),
    }


def nfw_outer_prediction(inner, outer, v200_grid):
    scores = np.concatenate([score for _, score in nfw_grid_scores(*inner, v200_grid, C200_GRID)])
    best_index = np.unravel_index(scores.argmin(), scores.shape)
    best_score = float(scores[best_index])
    v200, concentration = float(v200_grid[best_index[0]]), float(C200_GRID[best_index[1]])
    eligible_v, eligible_c = np.nonzero(scores <= best_score + max(TRAIN_DELTA_CHI2))
    delta_chi2 = scores[eligible_v, eligible_c] - best_score
    model = nfw_curve(*outer, v200, concentration)
    speeds = nfw_curve(*outer, v200_grid[eligible_v, None], C200_GRID[eligible_c, None])
    profiles = {}
    for cutoff in TRAIN_DELTA_CHI2:
        selected = speeds[delta_chi2 <= cutoff]
        drops = selected[:, 0] - selected[:, -1]
        profiles[f"{cutoff:.2f}"] = {
            "count": len(selected),
            "outer_speed_envelope_km_s": [selected.min(axis=0).tolist(), selected.max(axis=0).tolist()],
            "speed_drop_range_km_s": [float(drops.min()), float(drops.max())],
        }
    return {
        "v200_km_s": v200,
        "c200": concentration,
        "training_diagonal_chi2": best_score,
        "on_grid_boundary": v200 in v200_grid[[0, -1]] or concentration in C200_GRID[[0, -1]],
        "speed_km_s": model.tolist(),
        "inner_fit_profiles_by_delta_chi2": profiles,
    }


def evaluate(radius, angles, vbar2, vqumond, matched, crosswalk, hashes):
    train = angles <= TRAIN_LIMIT_ARCSEC
    rows = [row for row, keep in zip(matched, train) if keep]
    if len(rows) != 16 or {row["source"] for row in rows} != {H_ALPHA}:
        raise ValueError("The inner fit must use 16 published H-alpha observations")
    inner_speed, inner_error = np.asarray(
        [(row["primary_speed_km_s"], row["shared_quoted_error_km_s"]) for row in rows]
    ).T
    overlap = {row["radius_arcsec"]: row for row in crosswalk["halpha_and_hi_at_common_angular_radii"]}
    test = np.array([angle >= TEST_MIN_ARCSEC and angle in overlap for angle in angles])
    if not np.array_equal(angles[test], [240, 270, 300, 390, 420]):
        raise ValueError("The shared outer test must use the same five angular radii for both tracers")
    observations = {
        tracer: np.asarray([(overlap[a][f"{tracer}_velocity_km_s"], overlap[a][f"{tracer}_quoted_error_km_s"])
                            for a in angles[test]]).T
        for tracer in ("halpha", "hi")
    }
    models = {"qumond": {"speed_km_s": vqumond[test].tolist()}}
    outer = (radius[test], vbar2[test])
    extended_grid = np.linspace(30.0, 500.0, 1881)
    for extra_scatter in (0, 6):
        inner = (radius[train], vbar2[train], inner_speed, np.hypot(inner_error, extra_scatter))
        for grid in (V200_GRID, extended_grid):
            label = f"nfw_v200_max_{int(grid[-1])}_extra_scatter_{extra_scatter}_km_s"
            models[label] = nfw_outer_prediction(inner, outer, grid)
    for model in models.values():
        model["outer_residuals"] = {name: outer_summary(np.asarray(model["speed_km_s"]), *data)
                                    for name, data in observations.items()}
    return {
        "inputs_sha256": hashes,
        "training": {"tracer": H_ALPHA, "angles_arcsec": angles[train].tolist(),
                     "v200_ranges_km_s": [V200_GRID[[0, -1]].tolist(), extended_grid[[0, -1]].tolist()],
                     "c200_range": C200_GRID[[0, -1]].tolist(), "h0_km_s_mpc": H0},
        "holdout": {"angles_arcsec": angles[test].tolist(), "force_radii_kpc": radius[test].tolist(),
                    "observations": {name: {"speed_km_s": speed.tolist(), "error_km_s": error.tolist(),
                                            "speed_drop_240_to_420_arcsec_km_s": float(speed[0] - speed[-1])}
                                     for name, (speed, error) in observations.items()}},
        "models": models,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = evaluate(*read_inputs(args.report_dir))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
