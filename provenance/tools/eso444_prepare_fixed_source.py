"""Prepare axisymmetric ESO 444-G084 baryon inputs for LagRamses gravity type -5."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ddo154_hi_force import HELIUM_FACTOR
from ddo154_prepare_fixed_source import (
    BOX_KPC,
    EDGE_HALF_WIDTH_KPC,
    SURFACE_DENSITY_TO_CODE,
    UNIT_DENSITY,
    UNIT_LENGTH_CM,
    gas_table,
    radial_integral,
    write_profile,
)
from eso444_mhongoose_hi import CONFIGS, DISTANCE_MPC, EDGES_ARCSEC, GEOMETRIES, PC_PER_ARCSEC


REFERENCE_DISK_ML = 0.5
WISE_LOG_STELLAR_MASS = 6.69  # de Blok et al. (2024), MHONGOOSE Table 1


def stellar_profile(profile, catalogue):
    matching = [line.split() for line in catalogue.read_text().splitlines()
                if line.split()[:1] == ["ESO444-G084"]]
    if len(matching) != 1:
        raise ValueError("Expected one ESO 444-G084 SPARC catalogue row")
    fields = matching[0]
    distance, light, scale_length = (float(fields[index]) for index in (2, 7, 11))
    if not np.all(np.isfinite([distance, light, scale_length])) or min(distance, light, scale_length) <= 0:
        raise ValueError("Invalid SPARC distance, luminosity, or scale length")
    factor = DISTANCE_MPC / distance
    radius, disk, bulge = np.loadtxt(profile, ndmin=2).T
    if (
        len(radius) < 2 or not np.isfinite([radius, disk, bulge]).all() or radius[0] <= 0
        or radius[-1] * factor >= BOX_KPC / 2 or np.any(np.diff(radius) <= 0)
        or np.any(disk <= 0) or np.any(bulge != 0)
    ):
        raise ValueError("Expected an ordered, positive, disk-only SPARC decomposition")
    # As in the DDO 154 input, normalize the circularized profile to the
    # independent total photometric luminosity at the adopted distance.
    return np.r_[0, radius * factor], np.r_[disk[0], disk], 1e9 * light * factor**2, scale_length * factor


def gas_profile(table, configuration, geometry):
    with table.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream)
                if row["configuration"] == configuration and row["geometry"] == geometry]
    if len(rows) != len(EDGES_ARCSEC) - 1:
        raise ValueError("Missing MHONGOOSE annuli for the requested geometry")
    np.testing.assert_array_equal([float(row["r_inner_arcsec"]) for row in rows], EDGES_ARCSEC[:-1])
    np.testing.assert_array_equal([float(row["r_outer_arcsec"]) for row in rows], EDGES_ARCSEC[1:])
    edges = EDGES_ARCSEC * PC_PER_ARCSEC / 1000
    hydrogen = np.array([float(row["detected_sigma_hi_msun_pc2"]) for row in rows])
    mass = np.array([float(row["detected_hi_mass_msun"]) for row in rows])
    annular_area = np.pi * 1e6 * np.diff(edges**2)
    np.testing.assert_allclose(mass, hydrogen * annular_area, rtol=2e-14, atol=1e-9)
    if not np.all(np.isfinite(hydrogen)):
        raise ValueError("Nonfinite signed hydrogen surface density")
    # Remove only negative annulus means. Preserve signed contributions in
    # all positive annuli and record the exact mass change.
    nonnegative = np.maximum(hydrogen, 0)
    radius, density = gas_table(edges, nonnegative)
    expected = float(np.maximum(mass, 0).sum()) * HELIUM_FACTOR
    np.testing.assert_allclose(radial_integral(radius, density), expected, rtol=1e-10)
    return radius, density, {
        "detected_hi_mass_from_signed_annuli_msun": float(mass.sum()),
        "hi_mass_added_by_clipping_negative_annuli_msun": float((-np.minimum(mass, 0)).sum()),
        "gas_mass_msun_including_helium": expected,
        "gas_helium_factor": HELIUM_FACTOR,
        "gas_ring_transition_half_width_kpc": EDGE_HALF_WIDTH_KPC,
        "gas_last_annular_edge_kpc": float(edges[-1]),
    }


def prepare(args):
    star_r, light, luminosity, scale_length = stellar_profile(args.stars, args.catalogue)
    raw_luminosity = radial_integral(star_r, light)
    stellar_mass = luminosity * REFERENCE_DISK_ML if args.stellar_normalization == "sparc" else 10**WISE_LOG_STELLAR_MASS
    star_density = light * (stellar_mass / raw_luminosity)
    gas_r, gas_density, gas_totals = gas_profile(args.annuli, args.configuration, args.geometry)
    contract = {
        "scope": "Axisymmetric fixed-source pilot with SPARC stellar light and detected MHONGOOSE atomic gas",
        "galaxy": "ESO444-G084",
        "distance_mpc": DISTANCE_MPC,
        "unit_length_cm": UNIT_LENGTH_CM,
        "unit_density_g_cm3": UNIT_DENSITY,
        "surface_density_to_code_per_msun_pc2": SURFACE_DENSITY_TO_CODE,
        "stellar_normalization": args.stellar_normalization,
        "stellar_mass_msun": radial_integral(star_r, star_density),
        "effective_sparc_stellar_mass_to_light": stellar_mass / luminosity,
        "sparc_luminosity_at_adopted_distance_lsun": luminosity,
        "raw_circularized_light_integral_lsun": raw_luminosity,
        "stellar_outer_edge_kpc": float(star_r[-1]),
        "scaled_sparc_disk_scale_length_kpc": scale_length,
        "star_exp_scaleheight_code": 0.196 * scale_length**0.633 / BOX_KPC,
        "gas_exp_scaleheight_code": args.gas_height_kpc / BOX_KPC,
        "mhongoose_configuration": args.configuration,
        "fixed_geometry": args.geometry,
        "gas_taper_start_code": float(gas_r[-1] / BOX_KPC),
        "gas_taper_end_code": float((gas_r[-1] + 0.5) / BOX_KPC),
        **gas_totals,
        "inputs_sha256": {
            name: sha256(path.read_bytes()).hexdigest()
            for name, path in (("stars", args.stars), ("catalogue", args.catalogue), ("annuli", args.annuli))
        },
    }
    args.output.mkdir()
    write_profile(args.output / "star_profile_code.dat", star_r, star_density)
    write_profile(args.output / "hi_profile_code.dat", gas_r, gas_density)
    with (args.output / "source_contract.json").open("x") as stream:
        json.dump(contract, stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stars", type=Path)
    parser.add_argument("catalogue", type=Path)
    parser.add_argument("annuli", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stellar-normalization", choices=("sparc", "wise"), default="sparc")
    parser.add_argument("--configuration", choices=CONFIGS, default="r10_t00")
    parser.add_argument("--geometry", choices=GEOMETRIES, default="Namumba2025")
    parser.add_argument("--gas-height-kpc", type=float, default=0.2)
    args = parser.parse_args()
    if not np.isfinite(args.gas_height_kpc) or args.gas_height_kpc <= 0:
        parser.error("Gas scale height must be positive and finite")
    prepare(args)


if __name__ == "__main__":
    main()
