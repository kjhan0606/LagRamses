"""Compare archived NGC 7793 forces with NFW haloes set by photometry."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from ddo154_photometric_halo import CONCENTRATION_OFFSETS_DEX, STELLAR_OFFSETS_DEX
from ngc2403_external_halo import DARK_FRACTION, G, H, dm_v2, halo_parameters
from ngc7793_outer_holdout import read_inputs, sha256


RESULTS = Path(__file__).resolve().parents[1] / "results"
HOLDOUT = RESULTS / "ngc7793_outer_holdout_20261203" / "summary.json"
THINGS = RESULTS / "ngc7793_things_outer_20261203" / "summary.json"


def compare_curve(speed, observations):
    residuals = speed - observations
    return {
        "rms_velocity_residual_km_s": float(np.sqrt(np.mean(residuals**2))),
        "mean_velocity_residual_km_s": float(np.mean(residuals)),
        "rms_log_acceleration_residual_dex": float(np.sqrt(np.mean((2 * np.log10(speed / observations))**2))),
        "speed_drop_km_s": float(speed[0] - speed[-1]),
    }


def evaluate(report_dir, sparc_catalogue):
    radius, angles, baryon2, qumond, _, crosswalk, hashes = read_inputs(report_dir)
    distance = crosswalk["distance_mpc"]
    sparc, = [line.split() for line in sparc_catalogue.read_text().splitlines() if line.strip().startswith("NGC7793 ")]
    if float(sparc[2]) != distance:
        raise ValueError("The archived force grid and SPARC luminosity must use the same distance")
    luminosity = float(sparc[7]) * 1e9
    anchors = {
        "things_kroupa_ml_with_sparc_luminosity": 0.22 * luminosity / 1.06,
        "phangs_chabrier_stellar_mass": 10**9.36 * (distance / 3.62)**2,
    }

    contract_file = report_dir / "source_contract.json"
    manifest = report_dir / "result.sha256"
    contract_digest = sha256(contract_file)
    if f"{contract_digest}  {contract_file.name}" not in manifest.read_text().splitlines():
        raise ValueError("The prescribed baryonic source fails its checksum")
    contract = json.loads(contract_file.read_text())
    if contract["stellar_ml"] != 0.5:
        raise ValueError("Expected the archived stellar force at M/L = 0.5")

    holdout = json.loads(HOLDOUT.read_text())
    things = json.loads(THINGS.read_text())
    outer = holdout["holdout"]
    if holdout["inputs_sha256"] != hashes or things["inputs_sha256"]["outer_holdout_json"] != sha256(HOLDOUT):
        raise ValueError("The velocity-reduction archive does not match the checked force inputs")
    outer_angles = np.asarray(outer["angles_arcsec"])
    shared_angles = np.asarray(things["common_angles_arcsec"])
    outer_idx = np.searchsorted(angles, outer_angles)
    shared_idx = np.searchsorted(outer_angles, shared_angles)
    np.testing.assert_array_equal(angles[outer_idx], outer_angles)
    np.testing.assert_array_equal(outer_angles[shared_idx], shared_angles)
    np.testing.assert_array_equal(radius[outer_idx], outer["force_radii_kpc"])
    np.testing.assert_array_equal(qumond[outer_idx], holdout["models"]["qumond"]["speed_km_s"])

    observed = {tracer: np.asarray(data["speed_km_s"]) for tracer, data in outer["observations"].items()}
    shared = {tracer: np.asarray(values) for tracer, values in things["observed_speed_km_s"].items()}
    for tracer, values in observed.items():
        np.testing.assert_array_equal(values[shared_idx], shared[tracer])

    outer_radius = radius[outer_idx]
    outer_baryon2 = baryon2[outer_idx]
    inclination, inclination_error = map(float, sparc[5:7])
    if inclination != things["halpha_original_inclination_deg"]:
        raise ValueError("The H-alpha projection and SPARC inclination disagree")
    inclinations = inclination + np.array([-inclination_error, 0, inclination_error])
    projected = observed["halpha"] * np.sin(np.deg2rad(inclination))
    halpha_at_inclination = projected / np.sin(np.deg2rad(inclinations))[:, None]

    def score(speed):
        return {
            "speed_km_s": speed.tolist(),
            "outer_240_to_420_arcsec": {name: compare_curve(speed, values) for name, values in observed.items()},
            "shared_240_to_390_arcsec": {name: compare_curve(speed[shared_idx], values)
                                         for name, values in shared.items()},
            "halpha_outer_inclination_scan_rms_km_s": [
                compare_curve(speed, velocity)["rms_velocity_residual_km_s"]
                for velocity in halpha_at_inclination
            ],
        }

    nfw = {}
    for anchor, mstar in anchors.items():
        scenarios = []
        for stellar_offset, concentration_offset in product(STELLAR_OFFSETS_DEX, CONCENTRATION_OFFSETS_DEX):
            m200, r200, c200 = halo_parameters(mstar, stellar_offset, concentration_offset)
            np.testing.assert_allclose(dm_v2(r200, m200, r200, c200) * r200 / G, DARK_FRACTION * m200, rtol=1e-12)
            speed2 = outer_baryon2 + dm_v2(outer_radius, m200, r200, c200)
            scenarios.append({
                "stellar_offset_dex": stellar_offset,
                "concentration_offset_dex": concentration_offset,
                "dmo_m200c_msun": m200,
                "r200c_kpc": r200,
                "c200c": c200,
                **score(np.sqrt(speed2)),
            })
        nfw[anchor] = scenarios

    return {
        "scope": "Spherical uncontracted NFW referenced to photometry, with both models using the archived fixed baryonic source",
        "distance_mpc": distance,
        "force_source_stellar_mass_to_light": 0.5,
        "sparc_luminosity_lsun_3p6um": luminosity,
        "stellar_mass_anchors_chabrier_msun": anchors,
        "h0_km_s_mpc": 1000 * H,
        "dark_fraction_of_dmo_halo": DARK_FRACTION,
        "inputs_sha256": hashes | {"source_contract": contract_digest, "outer_holdout": sha256(HOLDOUT), "things_check": sha256(THINGS),
                                 "sparc_catalogue": sha256(sparc_catalogue)},
        "outer_angles_arcsec": outer_angles.tolist(),
        "outer_force_radii_kpc": outer_radius.tolist(),
        "shared_angles_arcsec": shared_angles.tolist(),
        "halpha_outer_inclinations_deg": inclinations.tolist(),
        "outer_observations_km_s": {key: val.tolist() for key, val in observed.items()},
        "shared_observations_km_s": {key: val.tolist() for key, val in shared.items()},
        "outer_compiled_baryonic_speed_km_s": np.sqrt(outer_baryon2).tolist(),
        "qumond": score(qumond[outer_idx]),
        "nfw_plus_baryons": nfw,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("force_report", type=Path)
    parser.add_argument("sparc_catalogue", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = evaluate(args.force_report, args.sparc_catalogue)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
