"""Measure local acceleration contrasts on the archived NGC 2403 curves."""

import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np


RESULTS = Path(__file__).resolve().parents[1] / "results"
HALO_CURVES = "ngc2403_external_halo_1324385"
BOX_CURVES = "ngc2403_fr02_boxes_20261118/box_size"
STRIDES = (1, 2, 4)


def read_rings(directory):
    source = RESULTS / directory
    manifest = (source / "results.sha256").read_text().splitlines()
    hashes = {name: digest for digest, name in (row.split() for row in manifest)}
    raw = (source / "rings.csv").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != hashes["rings.csv"]:
        raise ValueError(f"Checksum mismatch in {source / 'rings.csv'}")
    return np.genfromtxt(io.BytesIO(raw), names=True, delimiter=",", dtype=None, encoding="utf-8"), digest


def contrast_weights(log_radius, stride):
    """Subtract the line through the two endpoints from the central sample."""
    center = np.arange(stride, len(log_radius) - stride)
    triplets = np.column_stack((center - stride, center, center + stride))
    left, middle, right = log_radius[triplets].T
    right_weight = (middle - left) / (right - left)
    weights = np.column_stack((right_weight - 1, np.ones_like(middle), -right_weight))
    return triplets, weights


def rms(values):
    return float(np.sqrt(np.mean(values**2)))


def analyze(halo_curves, box_curves):
    cases = []
    for ml in (0.29, 0.41, 0.5, 0.7):
        rings = np.sort(halo_curves[halo_curves["stellar_ml"] == ml], order="radius_kpc")
        radius = rings["radius_kpc"]
        if len(radius) != 64 or np.any(np.diff(radius) <= 0) or np.any(radius <= 0):
            raise ValueError("Expected 64 strictly increasing positive ring radii")
        log_radius = np.log10(radius)
        fields = ("vobs", "vbar", "vqumond", "vnfw")
        log_acceleration = {}
        for field in fields:
            speed = rings[field]
            if not np.all(np.isfinite(speed) & (speed > 0)):
                raise ValueError(f"Invalid circular speed in {field}")
            # The conversion to SI adds the same constant to each ring.
            log_acceleration[field] = 2 * np.log10(speed) - log_radius
        sigma_log = 2 * rings["sigma_vobs"] / (np.log(10) * rings["vobs"])
        if not np.all(np.isfinite(sigma_log) & (sigma_log > 0)):
            raise ValueError("Invalid observational speed errors")

        box_change = None
        if ml in (0.5, 0.7):
            selected = (box_curves["stellar_ml"] == ml) & (box_curves["model"] == "vqumond")
            box_velocity = []
            for side in (192, 256):
                selected_rings = np.sort(box_curves[selected & (box_curves["box_kpc"] == side)], order="radius_kpc")
                np.testing.assert_array_equal(selected_rings["radius_kpc"], radius)
                box_velocity.append(selected_rings["vmodel_km_s"])
            np.testing.assert_allclose(box_velocity[1], rings["vqumond"], rtol=1e-12, atol=0)
            box_change = 2 * np.log10(box_velocity[1] / box_velocity[0])

        for stride in STRIDES:
            triplets, weights = contrast_weights(log_radius, stride)
            delta = {field: np.sum(weights * values[triplets], axis=1) for field, values in log_acceleration.items()}
            sigma = np.sqrt(np.sum((weights * sigma_log[triplets])**2, axis=1))
            model_delta = delta["vqumond"] - delta["vnfw"]
            cases.append({
                "stellar_ml": ml,
                "stride": stride,
                "windows": len(sigma),
                "median_span_kpc": float(np.median(radius[triplets[:, 2]] - radius[triplets[:, 0]])),
                "median_propagated_diagonal_error_dex": float(np.median(sigma)),
                "rms_observed_contrast_dex": rms(delta["vobs"]),
                "rms_baryon_contrast_dex": rms(delta["vbar"]),
                "rms_qumond_minus_observed_dex": rms(delta["vqumond"] - delta["vobs"]),
                "rms_nfw_minus_observed_dex": rms(delta["vnfw"] - delta["vobs"]),
                "rms_qumond_minus_nfw_dex": rms(model_delta),
                "median_model_separation_over_diagonal_error": float(np.median(abs(model_delta) / sigma)),
                "centers_above_diagonal_error_kpc": radius[triplets[abs(model_delta) > sigma, 1]].tolist(),
                "max_qumond_box_shift_dex": None if box_change is None else float(
                    np.max(abs(np.sum(weights * box_change[triplets], axis=1)))
                ),
            })
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    halo_curves, halo_hash = read_rings(HALO_CURVES)
    box_curves, box_hash = read_rings(BOX_CURVES)
    result = {
        "scope": "NGC 2403 fixed-source pilot at nominal geometry, using only archived forces",
        "errors": "First-order propagated diagonal SPARC speed errors for an individual window",
        "input_sha256": {f"{HALO_CURVES}/rings.csv": halo_hash, f"{BOX_CURVES}/rings.csv": box_hash},
        "cases": analyze(halo_curves, box_curves),
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
