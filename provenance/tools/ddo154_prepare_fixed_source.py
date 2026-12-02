#!/usr/bin/env python3
"""Prepare a centered DDO 154 stellar and atomic-gas source for LagRamses."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ddo154_hi_force import HELIUM_FACTOR, SPARC_DISTANCE_MPC, iorio_profile


PC_CM = 3.0856775814913673e18
SOLAR_MASS_G = 1.98847e33
BOX_KPC = 64.0
UNIT_LENGTH_CM = BOX_KPC * 1000 * PC_CM
UNIT_DENSITY = 1e-24
SURFACE_DENSITY_TO_CODE = SOLAR_MASS_G / (PC_CM**2 * UNIT_DENSITY * UNIT_LENGTH_CM)
# Distinct radii for the LagRamses linear interpolator at each gas ring edge.
EDGE_HALF_WIDTH_KPC = 1e-6


def radial_integral(radius, surface):
    """Integrate 2 pi R times the piecewise-linear profile, with R in kpc."""
    lo, hi = radius[:-1], radius[1:]
    weights = ((2 * lo + hi) * surface[:-1] + (lo + 2 * hi) * surface[1:]) / 6
    return float(2 * np.pi * 1e6 * np.dot(hi - lo, weights))


def read_stars(profile, catalogue):
    rows = [line.split() for line in catalogue.read_text().splitlines()
            if line.split()[:1] == ["DDO154"]]
    if len(rows) != 1 or float(rows[0][2]) != SPARC_DISTANCE_MPC:
        raise ValueError("Unexpected DDO 154 catalogue distance")
    luminosity = float(rows[0][7]) * 1e9
    scale_length = float(rows[0][11])
    if not np.isfinite([luminosity, scale_length]).all() or min(luminosity, scale_length) <= 0:
        raise ValueError("Invalid DDO 154 luminosity or radial scale length")
    radius, disk, bulge = np.loadtxt(profile).T
    if (len(radius) < 2 or not np.isfinite([radius, disk, bulge]).all()
            or radius[0] <= 0 or radius[-1] >= BOX_KPC / 2
            or np.any(np.diff(radius) <= 0) or np.any(disk <= 0) or np.any(bulge != 0)):
        raise ValueError("Expected an ordered, positive, disk-only SPARC light profile")
    radius = np.r_[0, radius]
    disk = np.r_[disk[0], disk]
    return radius, disk, luminosity, scale_length


def gas_table(edges, hydrogen):
    """Preserve the measured ring densities and locally smooth the jumps."""
    radius = np.r_[0.0, np.column_stack(
        [edges[1:] - EDGE_HALF_WIDTH_KPC, edges[1:] + EDGE_HALF_WIDTH_KPC]
    ).ravel()]
    surface = np.r_[np.repeat(hydrogen, 2), 0.0] * HELIUM_FACTOR
    if np.any(np.diff(radius) <= 0):
        raise ValueError("Gas annuli are too narrow for the interpolation transition")
    return radius, surface


def write_profile(path, radius, surface):
    with path.open("x") as file:
        file.write(f"{radius.size}\n")
        np.savetxt(file, np.column_stack([radius / BOX_KPC, surface * SURFACE_DENSITY_TO_CODE]), fmt="%.17e")


def prepare(args):
    star_radius, light, luminosity, scale_length = read_stars(args.stars, args.catalogue)
    raw_luminosity = radial_integral(star_radius, light)
    light_scale = luminosity / raw_luminosity
    star_density = light * light_scale * args.stellar_ml
    edges, hydrogen, _, _, _ = iorio_profile(args.iorio)
    gas_radius, gas_density = gas_table(edges, hydrogen)
    annular_gas_mass = float(np.pi * 1e6 * HELIUM_FACTOR * np.dot(np.diff(edges**2), hydrogen))
    gas_mass = radial_integral(gas_radius, gas_density)
    if not np.isclose(gas_mass, annular_gas_mass, rtol=1e-10, atol=0):
        raise ValueError("Linear interpolation changed the annular gas mass")
    # SPARC section III.3, with length and scale height both in kpc.
    star_height = 0.196 * scale_length**0.633
    contract = {
        "scope": "axisymmetric fixed-source pilot using SPARC stellar light and Iorio 2017 atomic gas",
        "distance_mpc": SPARC_DISTANCE_MPC,
        "unit_length_cm": UNIT_LENGTH_CM,
        "unit_density_g_cm3": UNIT_DENSITY,
        "surface_density_to_code_per_msun_pc2": SURFACE_DENSITY_TO_CODE,
        "stellar_mass_to_light": args.stellar_ml,
        "stellar_mass_msun": radial_integral(star_radius, star_density),
        "gas_mass_msun_including_helium": gas_mass,
        "gas_helium_factor": HELIUM_FACTOR,
        "star_exp_scaleheight_code": star_height / BOX_KPC,
        "gas_exp_scaleheight_code": args.gas_height_kpc / BOX_KPC,
        # The table itself reaches zero before the operator's extra taper starts.
        "gas_taper_start_code": float(gas_radius[-1] / BOX_KPC),
        "gas_taper_end_code": float((gas_radius[-1] + 0.5) / BOX_KPC),
        "gas_last_annular_edge_kpc": float(edges[-1]),
        "gas_ring_transition_half_width_kpc": EDGE_HALF_WIDTH_KPC,
        "catalogue_luminosity_lsun_3p6um": luminosity,
        "raw_profile_luminosity_lsun_3p6um": raw_luminosity,
        "stellar_light_normalization": light_scale,
        "stellar_outer_edge_kpc": float(star_radius[-1]),
        "inputs_sha256": {path.name: sha256(path.read_bytes()).hexdigest()
                          for path in (args.stars, args.catalogue, args.iorio)},
    }
    args.output.mkdir()
    write_profile(args.output / "star_profile_code.dat", star_radius, star_density)
    write_profile(args.output / "hi_profile_code.dat", gas_radius, gas_density)
    (args.output / "source_contract.json").write_text(json.dumps(contract, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stars", type=Path, help="SPARC DDO154.dens")
    parser.add_argument("catalogue", type=Path, help="SPARC galaxy catalogue")
    parser.add_argument("iorio", type=Path, help="Iorio et al. DDO 154 radial table")
    parser.add_argument("output", type=Path)
    parser.add_argument("--stellar-ml", type=float, default=0.5)
    parser.add_argument("--gas-height-kpc", type=float, default=0.2)
    options = parser.parse_args()
    if (not np.isfinite([options.stellar_ml, options.gas_height_kpc]).all()
            or min(options.stellar_ml, options.gas_height_kpc) <= 0):
        parser.error("stellar mass-to-light ratio and gas height must be positive and finite")
    prepare(options)
