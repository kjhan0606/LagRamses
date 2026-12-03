"""Evaluate rotation-independent NFW references for DDO 154."""

import argparse
import csv
from hashlib import file_digest
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ddo154_compare_baryon_sources import ISOLATED, NEWTONIAN, read_run
from ddo154_hi_force import KPC_PER_ARCSEC, SPARC_DISTANCE_MPC
from ngc2403_external_halo import DARK_FRACTION, G, H, dm_v2, halo_parameters
from ngc2403_radial_contrast import contrast_weights


STELLAR_OFFSETS_DEX = (-0.15, 0, 0.15)
CONCENTRATION_OFFSETS_DEX = (-0.11, 0, 0.11)
SPARC_FEATURE = (1.97, 3.95, 5.92)
ANGULAR_FEATURE = np.array([120, 240, 360]) * KPC_PER_ARCSEC


def hash_file(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def from_catalogue(path, contract):
    """Use the tabulated forces on their own catalogue radii."""
    with ZipFile(path) as archive, archive.open("DDO154_rotmod.dat") as file:
        distance_header = file.readline().decode("ascii").split()
        if distance_header[:3] != ["#", "Distance", "="] or float(distance_header[3]) != SPARC_DISTANCE_MPC:
            raise ValueError("Unexpected DDO 154 rotation model or distance")
        radius, velocity, error, gas, disc, bulge = np.loadtxt(file, usecols=range(6), ndmin=2).T
    if np.any(bulge != 0):
        raise ValueError("Unexpected bulge in the DDO 154 reference")
    keep = (radius >= 1) & (velocity > 0) & (error > 0) & (error <= 0.1 * velocity)
    baryon = gas * abs(gas) + contract["stellar_mass_to_light"] * disc * abs(disc)
    if np.count_nonzero(keep) != 10 or np.any(baryon[keep] <= 0):
        raise ValueError("Unexpected selection or baryonic force in the SPARC reference")
    return {
        ("SPARC", r): (v, e, {NEWTONIAN: np.sqrt(v2)})
        for r, v, e, v2 in zip(radius[keep], velocity[keep], error[keep], baryon[keep])
    }


def evaluate(label, entries, anchors):
    radius = np.array([r for r, _ in entries])
    observed, error = np.array([[row[0], row[1]] for _, row in entries]).T
    baryon2 = np.array([row[2][NEWTONIAN] for _, row in entries])**2
    required_dm_mass = radius * (observed**2 - baryon2) / G
    feature_radii = SPARC_FEATURE if label == "SPARC" else ANGULAR_FEATURE
    match = np.isclose(radius[:, None], feature_radii, rtol=0, atol=1e-8)
    if not np.all(match.sum(axis=0) == 1):
        raise ValueError(f"Missing predefined feature radii for {label}")
    index = np.argmax(match, axis=0)
    log_radius = np.log10(radius[index])
    _, weights = contrast_weights(log_radius, 1)
    weights = weights[0]
    observed_contrast = float(weights @ (2 * np.log10(observed[index]) - log_radius))
    observed_contrast_error = float(np.linalg.norm(2 * weights * error[index] / (np.log(10) * observed[index])))
    summary = {
        "observed_feature_contrast_dex": observed_contrast,
        "observed_feature_diagonal_error_dex": observed_contrast_error,
        "newtonian_baryon_feature_contrast_dex": float(weights @ (np.log10(baryon2[index]) - log_radius)),
        "feature_radius_kpc": radius[index].tolist(),
        "outer_radius_kpc": float(radius[-1]),
        "outer_observed_km_s": float(observed[-1]),
        "outer_required_spherical_dark_mass_msun": float(required_dm_mass[-1]),
        "anchors": {},
    }
    if ISOLATED in entries[0][1][2]:
        qumond = np.array([row[2][ISOLATED] for _, row in entries])
        summary["isolated_qumond_feature_contrast_dex"] = float(weights @ (2 * np.log10(qumond[index]) - log_radius))
        summary["isolated_qumond_outer_speed_km_s"] = float(qumond[-1])

    rows = []
    for name, stellar_mass in anchors.items():
        scenarios = []
        for ds, dc in product(STELLAR_OFFSETS_DEX, CONCENTRATION_OFFSETS_DEX):
            m200, r200, c200 = halo_parameters(stellar_mass, ds, dc)
            halo2 = dm_v2(radius, m200, r200, c200)
            speed = np.sqrt(baryon2 + halo2)
            contrast = float(weights @ (2 * np.log10(speed[index]) - log_radius))
            scenarios.append({
                "stellar_offset_dex": ds, "concentration_offset_dex": dc,
                "dmo_m200c_msun": m200, "r200c_kpc": r200, "c200c": c200,
                "outer_nfw_plus_baryons_km_s": float(speed[-1]),
                "outer_nfw_dark_mass_msun": float(radius[-1] * halo2[-1] / G),
                "nfw_plus_baryons_feature_contrast_dex": contrast,
            })
            if ds == dc == 0:
                rows.extend({
                    "observation": label, "anchor": name, "radius_kpc": r, "vobs_km_s": v,
                    "vbar_km_s": np.sqrt(b2), "vnfw_plus_baryons_km_s": pred,
                    "nfw_dark_mass_msun": r * h2 / G, "required_spherical_dark_mass_msun": mass,
                } for r, v, b2, pred, h2, mass in zip(radius, observed, baryon2, speed, halo2, required_dm_mass))
        summary["anchors"][name] = scenarios
    return summary, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_contract", type=Path)
    parser.add_argument("output", type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--sparc-archive", type=Path)
    inputs.add_argument("--force-run", type=Path)
    args = parser.parse_args()
    contract = json.loads(args.source_contract.read_text())
    if contract["distance_mpc"] != SPARC_DISTANCE_MPC:
        raise ValueError("The DDO 154 photometric anchors are fixed to the SPARC distance")
    anchors = {
        "sparc_m_l_0p5": 0.5 * contract["catalogue_luminosity_lsun_3p6um"],
        "zhang_photometry": 8.35e6 * (SPARC_DISTANCE_MPC / 3.7)**2,
    }
    hashes = {"source_contract": hash_file(args.source_contract)}
    if args.force_run:
        _, source, curves, digests = read_run(args.force_run, require_external=False)
        if source != contract:
            raise ValueError("The force-run source contract differs from the requested source")
        hashes.update({name: digests[name] for name in ("analysis.json", "rotation_curves.csv")})
    else:
        curves = from_catalogue(args.sparc_archive, contract)
        hashes["sparc_rotmod_archive"] = hash_file(args.sparc_archive)
    grouped = {}
    for (label, radius), row in curves.items():
        grouped.setdefault(label, []).append((radius, row))
    report = {
        "scope": "Spherical uncontracted NFW halo calibrated without the DDO 154 rotation curve",
        "distance_mpc": SPARC_DISTANCE_MPC,
        "baryon_force": "compiled_matched_source" if args.force_run else "SPARC_catalogue_mass_model",
        "h0_km_s_mpc": 1000 * H,
        "dark_fraction_of_dmo_halo": DARK_FRACTION,
        "stellar_mass_anchors_msun": anchors,
        "inputs_sha256": hashes,
        "observations": {},
    }
    rows = []
    for label, entries in grouped.items():
        report["observations"][label], samples = evaluate(label, sorted(entries), anchors)
        rows.extend(samples)
    args.output.mkdir()
    with (args.output / "summary.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    with (args.output / "nominal_rings.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
