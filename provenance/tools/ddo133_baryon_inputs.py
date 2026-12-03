"""Measure DDO 133 map profiles before using the observed circular velocities."""

import argparse
import csv
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from astropy.coordinates import SkyCoord

from ddo52_baryon_inputs import measure
from sparc_feature_power import sha256


CENTER = SkyCoord("12h32m55.4s", "+31d32m14s")
DISTANCE_MPC = 3.5
INCLINATION_DEG = 38.9
POSITION_ANGLES_DEG = (0, 20)
TABLE_SHA256 = "d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285"
MAP_NAMES = (
    "DDO133_NA_X0_P_R.FITS",
    "DDO133_R_X0_P_R.FITS",
    "ddo133_irac1.fits",
)
MANIFEST_DIRECTORY = Path(__file__).resolve().parents[1] / "results/ddo133_public_inputs"
STELLAR_PROFILE = "UGC07698.1fx2a_noclean_fin.dat"
IRAC_SOLAR_FLUX_AT_10PC_JY = 280.9 * 10**(-0.4 * 3.24)


def ring_grid(archive):
    if sha256(archive) != TABLE_SHA256:
        raise ValueError(f"Unexpected ring archive checksum for {archive}")
    with ZipFile(archive) as table, table.open("finalrot/ddo133_onlinetab.txt") as stream:
        radii = np.loadtxt(stream, usecols=(0,))
    if not np.array_equal(radii, np.arange(11, 166, 11)):
        raise ValueError("Unexpected ring radii for DDO 133")
    edges = np.r_[radii - 5.5, radii[-1] + 5.5]
    return radii, edges


def stellar_annuli(profile, radii, edges):
    # S4G P3 columns are one-based in the release documentation.
    ellip, pa, intensity, magnitude, sky_error, radius = np.genfromtxt(
        profile, usecols=(5, 7, 42, 47, 48, 50), missing_values="INDEF",
        filling_values=np.nan, unpack=True,
    )
    valid = radius > 0
    r = radius[valid]
    values = np.array([ellip, pa, intensity, magnitude, sky_error])[:, valid]
    if (not np.all(np.isfinite(values)) or not np.all(np.diff(r) > 0)
            or r[0] > min(radii[0], edges[1]) or r[-1] < edges[-1]):
        raise ValueError("Invalid or incomplete S4G P3 photometry for DDO 133")
    if not (np.allclose(values[0], values[0, 0]) and np.allclose(values[1], values[1, 0])):
        raise ValueError("Expected fixed S4G P3 ellipses")

    cumulative_mjy = 3631e3 * 10**(-0.4 * values[3])
    # Fold the unresolved centre into the first stellar shell.
    stellar_edges = np.r_[0, edges[1:]]
    flux = np.diff(np.r_[0, np.interp(stellar_edges[1:], r, cumulative_mjy)])
    pc_per_arcsec = 1e6 * DISTANCE_MPC * np.deg2rad(1 / 3600)
    area_pc2 = np.pi * np.diff(stellar_edges**2) * pc_per_arcsec**2
    luminosity = flux * (DISTANCE_MPC * 1e5)**2 / (1000 * IRAC_SOLAR_FLUX_AT_10PC_JY)
    rows = []
    for i, radius_arcsec in enumerate(radii):
        rows.append({
            "sample_radius_arcsec": radius_arcsec,
            "inner_arcsec": stellar_edges[i],
            "outer_arcsec": stellar_edges[i + 1],
            "shell_mJy": flux[i],
            "shell_solar_luminosity": luminosity[i],
            "faceon_solar_luminosity_pc2": luminosity[i] / area_pc2[i],
            "isophote_MJy_sr": np.interp(radius_arcsec, r, values[2]),
            "p3_sky_term_MJy_sr": np.interp(radius_arcsec, r, values[4]),
        })
    return {
        "profile": profile.name,
        "stellar_ellipse_axis_ratio": float(1 - values[0, 0]),
        "stellar_ellipse_pa_deg_in_p3_pixel_convention": float(values[1, 0]),
        "last_p3_radius_arcsec": float(r[-1]),
        "signed_flux_to_last_p3_radius_mJy": float(cumulative_mjy[-1]),
        "nonpositive_shells": int(np.count_nonzero(flux <= 0)),
    }, rows


def verified_paths(directory, manifest):
    paths = {}
    for digest, name in map(str.split, manifest.read_text().splitlines()):
        path = directory / name
        if sha256(path) != digest:
            raise ValueError(f"Unexpected checksum for {path}")
        paths[name] = path
    return paths


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("littlethings_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()

    radii, edges = ring_grid(args.littlethings_directory / "iorio2017/finalrot.zip")
    directory = args.littlethings_directory / "ddo133"
    observed = verified_paths(directory, MANIFEST_DIRECTORY / "maps.sha256")
    s4g = verified_paths(directory / "s4g", MANIFEST_DIRECTORY / "s4g.sha256")
    stellar_meta, stellar_rows = stellar_annuli(s4g[STELLAR_PROFILE], radii, edges)
    maps = []
    rows = []
    for name in MAP_NAMES:
        path = observed[name]
        for pa in POSITION_ANGLES_DEG:
            meta, rings = measure(
                path, radii, edges, center=CENTER, inclination=np.deg2rad(INCLINATION_DEG),
                position_angle=np.deg2rad(pa), distance_mpc=DISTANCE_MPC, radio_object="DDO133",
            )
            maps.append({"position_angle_deg": pa, **meta})
            for ring in rings:
                radius_kpc = float(1e3 * DISTANCE_MPC * np.deg2rad(ring["radius_arcsec"] / 3600))
                rows.append({
                    "position_angle_deg": pa, "radius_kpc": radius_kpc,
                    "outside_one_kpc": radius_kpc > 1, **ring,
                })

    write_csv(args.output_directory / "ddo133_rings.csv", rows)
    write_csv(args.output_directory / "ddo133_stellar_annuli.csv", stellar_rows)
    with (args.output_directory / "ddo133_maps.json").open("x") as stream:
        json.dump({
            "center_icrs_deg": [CENTER.ra.deg, CENTER.dec.deg],
            "distance_mpc": DISTANCE_MPC,
            "inclination_deg": INCLINATION_DEG,
            "ring_archive_sha256": TABLE_SHA256,
            "ring_archive_columns_used": [0],
            "maps": maps,
            "stellar_photometry": stellar_meta,
        }, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
