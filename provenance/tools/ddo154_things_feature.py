"""Recover the THINGS DDO 154 curve and audit the local pressure correction."""

import argparse
import hashlib
import json
from pathlib import Path
import re
from tarfile import open as open_tar

import numpy as np

from ddo154_feature_uncertainty import interpolation_weights, sensitivity
from ddo154_hi_force import KPC_PER_ARCSEC, iorio_profile
from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_radial_contrast import contrast_weights


FIGURE_HASHES = {
    "fig15.ps": "328b54e91d4c2da8a2c2b3467904d14535a865e5f009b908e8cea549177d659c",
    "fig46.ps": "9338a39b35e38a9abe40cb481c7b618a3114e5a787aac244b6447cd5c4aaffcc",
}


def recover_error_path(figure, direction):
    """Read the line segments in one half of the grey error bars."""
    first = f"393 420 M 0 {direction * 28} l\n0 0 l\n"
    _, path = figure.split(first, 1)
    pattern = r"((-?\d+ -?\d+ m 0 -?\d+ l)\n0 0 l\n)+"
    block = re.match(pattern, path)
    if block is None:
        raise ValueError("Missing THINGS error bar path")
    offsets = np.asarray(re.findall(r"(-?\d+) (-?\d+) m 0 (-?\d+) l", block[0]), dtype=int)
    movement = offsets[:, :2].copy()
    lengths = np.r_[direction * 28, offsets[:, 2]]
    movement[:, 1] += lengths[:-1]
    origins = np.array([393, 420]) + np.vstack(([0, 0], np.cumsum(movement, axis=0)))
    if len(origins) != 61 or np.any(direction * lengths <= 0):
        raise ValueError("Expected 61 same-direction error bars")
    return origins, direction * lengths


def digitize_things(archive):
    # Read the published PostScript as data. No PostScript is executed.
    figures = {}
    with open_tar(archive, "r:*") as tar:
        for name, digest in FIGURE_HASHES.items():
            with tar.extractfile(name) as stream:
                raw = stream.read()
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError(f"Unexpected version of the de Blok et al. source: {name}")
            figures[name] = raw.decode("ascii")
    figure = figures["fig15.ps"]
    upper_origins, upper_lengths = recover_error_path(figure, 1)
    lower_origins, lower_lengths = recover_error_path(figure, -1)
    np.testing.assert_array_equal(upper_origins, lower_origins)
    x, y = upper_origins.T
    # Major ticks in the PostScript are R=0 and 8 kpc at x=365 and 2031,
    # and V=0 and 60 km/s at y=292 and 2261.
    plotted_radius = (x - 365) * 8 / (2031 - 365)
    angles = np.arange(6.5, 397., 6.5)
    # The published figure distance has one decimal place. Test it separately
    # from the exact angular grid used to align the data.
    np.testing.assert_allclose(np.rad2deg(plotted_radius / 4300) * 3600, angles, atol=0.7, rtol=0)
    speed = (y - 292) * 60 / (2261 - 292)
    error = (upper_lengths + lower_lengths) * 30 / (2261 - 292)
    envelopes = []
    for starting_y in (1333, 1306):
        _, path = figures["fig46.ps"].split(f"300 {starting_y} M ", 1)
        block = re.match(r"(?:\d+ -?\d+ l\n)+", path)
        if block is None:
            raise ValueError("Missing Figure 46 velocity envelope")
        increments = [int(dy) for dy in re.findall(r"\d+ (-?\d+) l", block[0])]
        envelopes.append(starting_y + np.r_[0, np.cumsum(increments)])
    upper, lower = envelopes
    # The top-left panel plots V=0 at 1258 and V=60 km/s at 2198.
    figure46_speed = ((upper + lower) / 2 - 1258) * 60 / 940
    figure46_error = (upper - lower) * 30 / 940
    np.testing.assert_allclose(figure46_speed, speed, rtol=0, atol=0.11)
    np.testing.assert_allclose(figure46_error, error, rtol=0, atol=0.04)
    figure_agreement = {
        "maximum_speed_difference_km_s": float(np.max(np.abs(figure46_speed - speed))),
        "maximum_error_difference_km_s": float(np.max(np.abs(figure46_error - error))),
    }
    return angles, speed, error, figure_agreement


def pressure_contrasts(radius, iorio_radius, rotating, circular):
    projection = interpolation_weights(iorio_radius, radius)
    log_radius = np.log10(radius)
    _, (weights,) = contrast_weights(log_radius, 1)
    pressure_term = circular**2 - rotating**2
    results = {}
    for multiplier in (0., 0.5, 1., 1.5, 2.):
        model = np.sqrt(rotating**2 + multiplier * pressure_term)
        sampled_speed = projection @ model
        results[str(multiplier)] = {
            "speed_km_s": sampled_speed.tolist(),
            "contrast_dex": float(weights @ (2 * np.log10(sampled_speed) - log_radius)),
        }
    difference = results["1.0"]["contrast_dex"] - results["0.0"]["contrast_dex"]
    return {"pressure_multiplier_scenarios": results, "published_pressure_contribution_dex": difference}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_archive", type=Path)
    parser.add_argument("observed_feature_json", type=Path)
    parser.add_argument("iorio_table", type=Path)
    parser.add_argument("secondary_corpus", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    angles, speed, error, figure_agreement = digitize_things(args.source_archive)
    corpus = json.loads(args.secondary_corpus.read_text())
    entry, = [row for row in corpus["galaxies"] if row["galaxy"] == "DDO154" and row["survey"] == "THINGS"]
    cr, cv, ce = np.asarray([[r[key] for key in ("Rad", "Vrot", "e_Vrot")] for r in entry["data"]]).T
    corpus_angles = np.rad2deg(cr / (1000 * entry["distance_Mpc"])) * 3600
    difference = np.abs(cv - speed)
    np.testing.assert_allclose(corpus_angles, angles, atol=0.01, rtol=0)

    inputs = (args.source_archive, args.observed_feature_json, args.iorio_table, args.secondary_corpus)
    observed = json.loads(args.observed_feature_json.read_text())
    _, _, iorio_radius, circular, _ = iorio_profile(args.iorio_table)
    rotating = np.loadtxt(args.iorio_table, usecols=2)
    cases = {}
    for label, comparison in observed["observational_contrasts"].items():
        radius = np.array(comparison["SPARC"]["radius_kpc"])
        projection = interpolation_weights(angles * KPC_PER_ARCSEC, radius)
        things, _ = sensitivity(radius, projection, speed, error)
        contrasts = pressure_contrasts(radius, iorio_radius, rotating, circular)
        np.testing.assert_allclose(contrasts["pressure_multiplier_scenarios"]["1.0"]["contrast_dex"],
                                   comparison["Iorio"]["contrast_dex"], atol=1e-12, rtol=0)
        cases[label] = {"THINGS": things, "Iorio": contrasts}

    summary = {
        "inputs_sha256": {path.name: sha256(path) for path in inputs} | FIGURE_HASHES,
        "things_rotation_curve": {"radius_arcsec": angles.tolist(), "speed_km_s": speed.round(3).tolist(),
                                  "plotted_error_km_s": error.round(3).tolist()},
        "figure_15_vs_46_check": figure_agreement,
        "secondary_corpus_check": {
            "maximum_speed_difference_km_s": float(difference.max()),
            "largest_speed_difference_radius_arcsec": float(angles[difference.argmax()]),
            "rms_speed_difference_km_s": float(np.sqrt(np.mean(difference**2))),
            "mean_corpus_error_km_s": float(np.mean(ce)),
            "mean_plotted_error_km_s": float(np.mean(error)),
        },
        "feature_contrasts": cases,
    }
    with args.output.open("x") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
