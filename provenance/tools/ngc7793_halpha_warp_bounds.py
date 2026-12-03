"""Bound the inclination variation needed by the NGC 7793 H-alpha outer curve."""

import argparse
import json
from pathlib import Path

import numpy as np

from ngc2403_cpu512_radial_holdout import sha256
from ngc7793_outer_shape import RESULTS


def inclination_fit(radii, model, observed, errors, reference_deg):
    if (len(radii) < 2 or not (radii.shape == model.shape == observed.shape == errors.shape)
            or not np.isfinite([radii, model, observed, errors]).all() or np.any(np.diff(radii) <= 0)
            or np.any(model <= 0) or np.any(observed <= 0) or np.any(errors < 0)
            or not 0 < reference_deg <= 90):
        raise ValueError("Expected increasing radii, positive speeds and nonnegative errors")
    projected = np.sin(np.deg2rad(reference_deg))
    lower_sine = np.maximum(0., (observed-errors) * projected / model)
    upper_sine = np.minimum(1., (observed+errors) * projected / model)
    if np.any(lower_sine > upper_sine):
        return dict(physical_projection_possible=False)
    lower, upper = np.rad2deg(np.arcsin([lower_sine, upper_sine]))
    peak_to_peak = max(0., float(lower.max()-upper.min()))
    central = observed * projected / model
    result = dict(physical_projection_possible=True, ring_intervals_deg=np.column_stack((lower, upper)).tolist(),
                  central_inclination_deg=[float(np.rad2deg(np.arcsin(v))) if 0 <= v <= 1 else None for v in central],
                  minimum_peak_to_peak_deg=peak_to_peak, minimum_decline_gradient_deg_per_kpc=None)
    if np.any(np.maximum.accumulate(lower[::-1])[::-1] > upper):
        return result

    # Each earlier ring must be able to reach each later one at this gradient.
    i, j = np.triu_indices(len(radii), 1)
    gradient = max(0., float(np.max((lower[i]-upper[j])/(radii[j]-radii[i]))))
    # The upper envelope of lower constraints is a feasible declining profile.
    envelope = np.max(lower[None, :] - gradient*np.maximum(radii[:, None]-radii[None, :], 0), axis=1)
    if np.any(envelope > upper+1e-10):
        raise ValueError("Declining profile exceeds a projected error interval")
    result.update(minimum_decline_gradient_deg_per_kpc=gradient, example_declining_inclination_deg=envelope.tolist())
    return result


def compare():
    halo_file = RESULTS / "ngc7793_photometric_halo_20261203/summary.json"
    holdout_file = RESULTS / "ngc7793_outer_holdout_20261203/summary.json"
    halo = json.loads(halo_file.read_text())
    if sha256(holdout_file) != halo["inputs_sha256"]["outer_holdout"]:
        raise ValueError("Rotation tracer does not match the photometric predictions")
    holdout = json.loads(holdout_file.read_text())["holdout"]
    angles = np.asarray(halo["outer_angles_arcsec"])
    np.testing.assert_array_equal(angles, [240., 270., 300., 390., 420.])
    np.testing.assert_array_equal(angles, holdout["angles_arcsec"])
    # The arcsec sampling is fixed in the projection test.
    radii = angles * (halo["distance_mpc"]*1000/206264.80624709636)
    observed, errors = (np.asarray(holdout["observations"]["halpha"][name])
                        for name in ("speed_km_s", "error_km_s"))
    reference = 47.
    models = [dict(model="QUMOND", **inclination_fit(
        radii, np.asarray(halo["qumond"]["speed_km_s"]), observed, errors, reference))]
    for anchor, cases in halo["nfw_plus_baryons"].items():
        for case in cases:
            models.append(dict(model="baryons + NFW", halo_anchor=anchor, stellar_offset_dex=case["stellar_offset_dex"],
                              concentration_offset_dex=case["concentration_offset_dex"],
                              **inclination_fit(radii, np.asarray(case["speed_km_s"]), observed, errors, reference)))
    return dict(scope="Fixed gravitational speeds, radii, and projected H-alpha error intervals. Projection only.",
                input_sha256={halo_file.parent.name: sha256(halo_file), holdout_file.parent.name: sha256(holdout_file)},
                angles_arcsec=angles.tolist(), radii_kpc=radii.tolist(), reference_inclination_deg=reference,
                models=models)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    payload = json.dumps(compare(), indent=2, allow_nan=False)
    with args.output.open("x") as handle:
        handle.write(payload + "\n")
