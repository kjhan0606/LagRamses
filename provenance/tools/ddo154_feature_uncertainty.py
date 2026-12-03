"""Propagate native DDO 154 ring errors through the fixed feature contrast."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from ddo154_hi_force import SPARC_DISTANCE_MPC, iorio_profile, observations, original_angular_radii
from ngc2403_radial_contrast import contrast_weights


def interpolation_weights(source_radius, target_radius):
    """Project native speeds linearly, with no extrapolation."""
    if (np.any(np.diff(source_radius) <= 0) or target_radius[0] < source_radius[0]
            or target_radius[-1] > source_radius[-1]):
        raise ValueError("Target radii must lie within a strictly increasing ring grid")
    right = np.searchsorted(source_radius, target_radius).clip(1, len(source_radius) - 1)
    left = right - 1
    fraction = (target_radius - source_radius[left]) / (source_radius[right] - source_radius[left])
    projection = np.zeros((len(target_radius), len(source_radius)))
    rows = np.arange(len(target_radius))
    projection[rows, left] = 1 - fraction
    projection[rows, right] = fraction
    return projection


def correlation_sigma_bounds(contributions):
    """Sharp first-order standard-deviation limits from the absolute marginal contributions."""
    upper = float(contributions.sum())
    lower = max(0.0, float(2 * contributions.max()) - upper)
    return [lower, upper]


def sensitivity(radius, projection, speed, error):
    log_radius = np.log10(radius)
    _, (weights,) = contrast_weights(log_radius, 1)
    # Disjoint interpolation supports fix each native speed's derivative sign.
    used = np.any(projection > 0, axis=0)
    if (np.any(projection < 0) or np.any(np.count_nonzero(projection > 0, axis=0) > 1)
            or not np.allclose(projection.sum(axis=1), 1) or np.any(speed[used] <= error[used])):
        raise ValueError("Expected disjoint ring supports and strictly positive perturbed speeds")

    def contrast(native_speed):
        return float(weights @ (2 * np.log10(projection @ native_speed) - log_radius))

    sampled_speed = projection @ speed
    jacobian = (2 * weights / (np.log(10) * sampled_speed)) @ projection
    contributions = np.abs(jacobian) * error
    corners = np.sign(jacobian) * error
    return {
        "radius_kpc": radius.tolist(),
        "sampled_speed_km_s": sampled_speed.tolist(),
        "contrast_dex": contrast(speed),
        "diagonal_sigma_dex": float(np.linalg.norm(contributions)),
        "all_correlations_sigma_bounds_dex": correlation_sigma_bounds(contributions),
        "ringwise_error_box_dex": [contrast(speed - corners), contrast(speed + corners)],
    }, contrast


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sparc", type=Path)
    parser.add_argument("original_angles", type=Path)
    parser.add_argument("iorio", type=Path)
    parser.add_argument("photometric_nfw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    nfw = json.loads(args.photometric_nfw.read_text())
    if nfw["distance_mpc"] != SPARC_DISTANCE_MPC or nfw["baryon_force"] != "SPARC_catalogue_mass_model":
        raise ValueError("Expected the catalogue-radius photometric NFW reference")
    nfw = nfw["observations"]["SPARC"]
    selected_radius = np.asarray(nfw["feature_radius_kpc"])
    radius, _, speed, error = observations(args.sparc)
    match = np.isclose(radius[:, None], selected_radius, rtol=0, atol=1e-8)
    if not np.all(match.sum(axis=0) == 1) or len(selected_radius) != 3 or np.any(np.diff(selected_radius) <= 0):
        raise ValueError("Expected three ordered reference radii uniquely matched to SPARC")
    index = np.argmax(match, axis=0)
    original_radius = original_angular_radii(args.original_angles, speed, error)[index]
    _, _, iorio_radius, iorio_speed, iorio_error = iorio_profile(args.iorio)
    iorio_rotation_speed = np.loadtxt(args.iorio, usecols=2)
    results = {}
    for label, target in (("catalogue", selected_radius), ("original_angles", original_radius)):
        sparc, _ = sensitivity(target, np.eye(3), speed[index], error[index])
        projection = interpolation_weights(iorio_radius, target)
        iorio, contrast = sensitivity(target, projection, iorio_speed, iorio_error)
        iorio["inclination_endpoint_contrast_dex"] = {}
        for inclination in (66.8, 69.0):
            ratio = np.sin(np.deg2rad(67.9)) / np.sin(np.deg2rad(inclination))
            # Preserve the published pressure contribution to V_c^2.
            shifted = np.sqrt(iorio_speed**2 + (ratio**2 - 1) * iorio_rotation_speed**2)
            iorio["inclination_endpoint_contrast_dex"][str(inclination)] = contrast(shifted)
        results[label] = {"SPARC": sparc, "Iorio": iorio}

    catalogue = results["catalogue"]
    for quantity in ("contrast_dex", "diagonal_sigma_dex"):
        key = "observed_feature_diagonal_error_dex" if quantity == "diagonal_sigma_dex" else "observed_feature_contrast_dex"
        if not np.isclose(catalogue["SPARC"][quantity], nfw[key], rtol=0, atol=1e-10):
            raise ValueError(f"SPARC {quantity} differs between the observation inputs and NFW archive")
    nfw_values = [case["nfw_plus_baryons_feature_contrast_dex"] for cases in nfw["anchors"].values() for case in cases]
    nfw_range = [min(nfw_values), max(nfw_values)]
    for result in catalogue.values():
        result["ringwise_box_minimum_minus_nfw_maximum_dex"] = result["ringwise_error_box_dex"][0] - nfw_range[1]
    hashes = {}
    for label in ("sparc", "original_angles", "iorio", "photometric_nfw"):
        with getattr(args, label).open("rb") as stream:
            hashes[label] = file_digest(stream, "sha256").hexdigest()
    report = {
        "distance_mpc": SPARC_DISTANCE_MPC,
        "inputs_sha256": hashes,
        "catalogue_photometric_nfw_contrast_range_dex": nfw_range,
        "observational_contrasts": results,
    }
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
