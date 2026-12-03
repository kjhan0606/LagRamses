"""Rank SPARC triplets by prominent baryonic acceleration structure."""

import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights


DISK_ML = np.array([0.3, 0.5, 0.7])
BULGE_ML = 0.7


def catalog_rows(source):
    return {
        cols[0]: (float(cols[2]), float(cols[5]), int(cols[17]), cols[18])
        for cols in (line.split() for line in source.splitlines()[98:])
        if cols
    }


def strongest_baryon_contrast(rotmod):
    radius, gas, disk, bulge = rotmod.T
    if not np.all(np.isfinite(rotmod)) or np.any(radius <= 0) or np.any(np.diff(radius) <= 0):
        raise ValueError("Expected finite baryonic profiles on strictly increasing positive radii")
    # A negative tabulated component speed contributes an outward radial force.
    gas_v2 = gas * abs(gas)
    v2 = gas_v2 + DISK_ML[:, None] * (disk * abs(disk)) + BULGE_ML * bulge * abs(bulge)
    best = None
    for stride in STRIDES:
        triplets, weights = contrast_weights(np.log10(radius), stride)
        left, middle, right = radius[triplets].T
        span = right - left
        good = (
            (left >= 1)
            & (span >= 0.5)
            & (span <= 4)
            & (np.min(v2[:, triplets], axis=(0, 2)) >= 100)
        )
        triplets, weights = triplets[good], weights[good]
        delta = np.sum(weights * np.log10(v2[:, triplets] / radius[triplets]), axis=2)
        stable = np.all(delta > 0, axis=0) | np.all(delta < 0, axis=0)
        if not np.any(stable):
            continue
        scores = np.where(stable, np.min(abs(delta), axis=0), -np.inf)
        winner = int(np.argmax(scores))
        if best is None or scores[winner] > best["min_abs_dex"]:
            a, b, c = radius[triplets[winner]]
            center = triplets[winner, 1]
            best = {
                "r_left_kpc": a,
                "r_center_kpc": b,
                "r_right_kpc": c,
                "stride": stride,
                "min_abs_dex": scores[winner],
                "contrast_ml03_dex": delta[0, winner],
                "contrast_ml05_dex": delta[1, winner],
                "contrast_ml07_dex": delta[2, winner],
                "signed_gas_force_fraction_ml05": gas_v2[center] / v2[1, center],
            }
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sparc_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    catalog = catalog_rows((args.sparc_directory / "SPARC_Lelli2016c.mrt").read_text())
    rank = []
    with ZipFile(args.sparc_directory / "Rotmod_LTG_official.zip") as archive:
        files = {
            Path(name).name.removesuffix("_rotmod.dat"): name
            for name in archive.namelist()
            if name.endswith("_rotmod.dat")
        }
        if files.keys() != catalog.keys():
            raise ValueError("SPARC catalogue and rotation-model archive have different galaxy names")
        eligible = 0
        for name, (distance, inclination, quality, reference) in catalog.items():
            if not (0 < distance <= 15 and 30 <= inclination < 70 and quality in (1, 2)):
                continue
            eligible += 1
            # Use ring coordinates and supplied baryon contributions only.
            model = np.loadtxt(io.BytesIO(archive.read(files[name])), usecols=(0, 3, 4, 5), ndmin=2)
            best = strongest_baryon_contrast(model)
            if best is not None:
                rank.append({
                    "galaxy": name,
                    "distance_mpc": distance,
                    "inclination_deg": inclination,
                    "quality": quality,
                    "reference": reference,
                    **best,
                })
    rank.sort(key=lambda row: (-row["min_abs_dex"], row["galaxy"]))
    if not rank:
        raise ValueError("No baryonic feature candidates in the selected catalogue")
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rank[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rank)
    print(f"{len(catalog)} catalogue galaxies, {eligible} geometry/quality matches, {len(rank)} scored")


if __name__ == "__main__":
    main()
