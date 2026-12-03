"""Trace the published THINGS velocities and compare the held-out predictions."""

import argparse
import json
from pathlib import Path

import fitz
import numpy as np

from ngc2403_cpu512_radial_holdout import sha256


FIGURE_SHA256 = "66a8e08cf3f348a98b20fe824c392f4b5560de1128e0cdfabe5e3be33d206108"
FIGURE_PAGE = 21
DISTANCE_KPC = 3610.0
HALPHA_INCLINATION_DEG = 47.0


def digitize_things(pdf):
    """Read the green circles marked dB08 on the vector plot in Figure C.1."""
    if sha256(pdf) != FIGURE_SHA256:
        raise ValueError("Unexpected version of the source PDF")
    # PDF coordinates of the R=0 and R=7 kpc ticks, and V=0 and V=120 km/s ticks.
    x0, x7 = 333.805878, 551.154175
    y0, y120 = 218.687958, 89.281799
    colors = (0.133333, 0.545098, 0.133333)
    with fitz.open(pdf) as doc:
        paths = doc[FIGURE_PAGE - 1].get_drawings()
    centers = sorted(
        ((mark["rect"].x0 + mark["rect"].x1) / 2, (mark["rect"].y0 + mark["rect"].y1) / 2)
        for mark in paths
        if mark["fill"] and np.allclose(mark["fill"], colors, rtol=0, atol=1e-5)
        and len(mark["items"]) == 8 and mark["rect"].y1 < 205  # Legend marker is below the data.
    )
    x, y = np.asarray(centers).T
    radius = (x - x0) * 7 / (x7 - x0)
    angles = np.rad2deg(radius / DISTANCE_KPC) * 3600
    native_angles = np.arange(6., 409., 6.)
    np.testing.assert_allclose(angles, native_angles, rtol=0, atol=0.01)
    bars = sorted(
        (bar["rect"].x0, bar["rect"].y0, bar["rect"].y1)
        for bar in paths
        if bar["type"] == "s" and bar["color"] and np.allclose(bar["color"], colors, rtol=0, atol=1e-5)
        and bar["rect"].width < 1e-5 and bar["rect"].y0 < 205
    )
    bx, upper_y, lower_y = np.asarray(bars).T
    np.testing.assert_allclose(bx, x, rtol=0, atol=1e-3)
    np.testing.assert_allclose((upper_y + lower_y) / 2, y, rtol=0, atol=1e-3)
    return native_angles, (y0 - y) * 120 / (y0 - y120), (lower_y - upper_y) * 60 / (y0 - y120)


def audit_secondary_corpus(path, angles, speed, plotted_error):
    corpus = json.loads(path.read_text())
    entry, = [row for row in corpus["galaxies"] if row["galaxy"] == "NGC7793" and row["survey"] == "THINGS"]
    distance_kpc = 1000 * entry["distance_Mpc"]
    archival_r, archival_v, archival_e = np.asarray(
        [[r[key] for key in ("Rad", "Vrot", "e_Vrot")] for r in entry["data"]]
    ).T
    archival_angle = np.rad2deg(archival_r / distance_kpc) * 3600
    np.testing.assert_allclose(archival_angle, angles, rtol=0, atol=0.01)
    np.testing.assert_allclose(archival_v, speed, rtol=0, atol=3e-5)
    return {
        "rows": len(angles),
        "max_angle_difference_arcsec": float(np.max(np.abs(archival_angle - angles))),
        "max_velocity_difference_km_s": float(np.max(np.abs(archival_v - speed))),
        "mean_corpus_error_km_s": float(np.mean(archival_e)),
        "mean_plotted_error_km_s": float(np.mean(plotted_error)),
        "max_absolute_error_bar_difference_km_s": float(np.max(np.abs(archival_e - plotted_error))),
    }


def inclination_required(adopted_speed, model_speed):
    """Match the H-alpha major-axis projected speed with the model speed fixed."""
    projected = adopted_speed * np.sin(np.deg2rad(HALPHA_INCLINATION_DEG))
    ratio = projected / model_speed
    if np.any((ratio <= 0) | (ratio > 1)):
        raise ValueError("No physical inclination for at least one sampled speed")
    return np.rad2deg(np.arcsin(ratio))


def compare(holdout, angles, things_speed):
    sampled_angles = np.asarray(holdout["holdout"]["angles_arcsec"])
    common = np.isin(sampled_angles, angles)
    if not np.array_equal(sampled_angles[common], [240, 270, 300, 390]):
        raise ValueError("The THINGS curve must cover exactly the four shared holdout radii")
    reference = things_speed[np.searchsorted(angles, sampled_angles[common])]
    observed = {"things_deblok08": reference}
    for tracer, row in holdout["holdout"]["observations"].items():
        observed[tracer] = np.asarray(row["speed_km_s"])[common]

    halpha = holdout["holdout"]["observations"]["halpha"]
    v = np.asarray(halpha["speed_km_s"])
    error = np.asarray(halpha["error_km_s"])
    models = {}
    for name, model in holdout["models"].items():
        speed = np.asarray(model["speed_km_s"])
        inc = inclination_required(v, speed)
        models[name] = {
            "rms_speed_residual_km_s": {
                label: float(np.sqrt(np.mean((speed[common] - data)**2))) for label, data in observed.items()
            },
            "speed_drop_240_to_390_arcsec_km_s": float(speed[common][0] - speed[common][-1]),
            "halpha_projection_only_inclination_deg": inc.tolist(),
            "halpha_projection_only_endpoint_decline_deg": float(inc[0] - inc[-1]),
            "halpha_projection_only_420_arcsec_quoted_error_endpoints_deg": inclination_required(
                v[-1] + error[-1] * np.array([-1, 1]), speed[-1]
            ).tolist(),
        }
    return {
        "common_angles_arcsec": sampled_angles[common].tolist(),
        "observed_speed_km_s": {label: speed.tolist() for label, speed in observed.items()},
        "observed_speed_drop_240_to_390_arcsec_km_s": {
            label: float(speed[0] - speed[-1]) for label, speed in observed.items()
        },
        "halpha_inclination_angles_arcsec": sampled_angles.tolist(),
        "halpha_original_inclination_deg": HALPHA_INCLINATION_DEG,
        "fixed_models": models,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bacchini_pdf", type=Path)
    parser.add_argument("holdout_json", type=Path)
    parser.add_argument("secondary_corpus", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    angles, speed, error = digitize_things(args.bacchini_pdf)
    result = compare(json.loads(args.holdout_json.read_text()), angles, speed)
    result["inputs_sha256"] = {
        "figure_pdf": FIGURE_SHA256, "outer_holdout_json": sha256(args.holdout_json),
        "secondary_corpus": sha256(args.secondary_corpus),
    }
    result["secondary_corpus_check"] = audit_secondary_corpus(args.secondary_corpus, angles, speed, error)
    result["digitized_things_curve"] = {
        "radius_arcsec": angles.tolist(), "speed_km_s": speed.round(3).tolist(),
        "plotted_error_km_s": error.round(3).tolist(),
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
