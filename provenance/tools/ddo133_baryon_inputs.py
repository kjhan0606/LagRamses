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
MANIFEST = Path(__file__).resolve().parents[1] / "results/ddo133_public_inputs/maps.sha256"


def ring_grid(archive):
    if sha256(archive) != TABLE_SHA256:
        raise ValueError(f"Unexpected ring archive checksum for {archive}")
    with ZipFile(archive) as table, table.open("finalrot/ddo133_onlinetab.txt") as stream:
        radii = np.loadtxt(stream, usecols=(0,))
    if not np.array_equal(radii, np.arange(11, 166, 11)):
        raise ValueError("Unexpected ring radii for DDO 133")
    edges = np.r_[radii - 5.5, radii[-1] + 5.5]
    return radii, edges


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("littlethings_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()

    radii, edges = ring_grid(args.littlethings_directory / "iorio2017/finalrot.zip")
    expected_hash = {name: digest for digest, name in map(str.split, MANIFEST.read_text().splitlines())}
    maps = []
    rows = []
    for name in MAP_NAMES:
        path = args.littlethings_directory / "ddo133" / name
        if sha256(path) != expected_hash[name]:
            raise ValueError(f"Unexpected map checksum for {path}")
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

    with (args.output_directory / "ddo133_rings.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output_directory / "ddo133_maps.json").open("x") as stream:
        json.dump({
            "center_icrs_deg": [CENTER.ra.deg, CENTER.dec.deg],
            "distance_mpc": DISTANCE_MPC,
            "inclination_deg": INCLINATION_DEG,
            "ring_archive_sha256": TABLE_SHA256,
            "ring_archive_columns_used": [0],
            "maps": maps,
        }, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
