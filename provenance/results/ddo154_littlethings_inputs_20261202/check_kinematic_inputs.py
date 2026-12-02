#!/usr/bin/env python3
"""Verify the DDO 154 LITTLE THINGS FITS footprints and Iorio table format."""

import argparse
import json
from pathlib import Path
import re

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np


def inspect_maps(directory):
    maps = {}
    footprints = {}
    sky_header = None
    for weight in ("NA", "R"):
        images = []
        for suffix, units in (("X0_P_R", "JY/B*M/S"), ("XMOM1", "METR/SEC"), ("XMOM2", "METR/SEC")):
            file = directory / f"DDO154_{weight}_{suffix}.FITS"
            with fits.open(file) as hdul:
                hdul.verify("exception")
                header = hdul[0].header
                if header["OBJECT"].strip() != "DDO154" or header["BUNIT"].strip() != units:
                    raise ValueError(f"Unexpected FITS target or units in {file}")
                sky = WCS(header, naxis=[1, 2]).to_header(relax=True)
                if sky_header is None:
                    sky_header = sky
                elif sky != sky_header:
                    raise ValueError(f"Sky WCS mismatch in {file}")
                data = hdul[0].data.squeeze().copy()
                if data.shape != (1024, 1024) or np.isinf(data).any():
                    raise ValueError(f"Unexpected image shape or infinite values in {file}")
                if suffix == "X0_P_R":
                    history = "\n".join(header["HISTORY"])
                    remag = re.search(r"REMAG\s+/NBLANK\s*=\s*(\d+)", history)
                    if not remag or "REMAG  /PIXVAL =  0.000E+00" not in history:
                        raise ValueError(f"Missing zero substitution metadata in {file}")
                    blank_count = int(remag[1])
                images.append(data)
        moment0, moment1, moment2 = images
        valid = np.isfinite(moment1)
        if (not np.isfinite(moment0).all()
                or not np.array_equal(valid, moment0 != 0)
                or not np.array_equal(valid, np.isfinite(moment2))
                or np.count_nonzero(~valid) != blank_count):
            raise ValueError(f"Projected blanking footprints disagree for weighting {weight}")
        footprints[weight] = valid
        maps[weight] = {
            "shape": list(moment0.shape),
            "valid_pixels": int(np.count_nonzero(valid)),
            "blanked_pixels": blank_count,
            "finite_zero_moment2_pixels": int(np.count_nonzero(valid & (moment2 == 0))),
        }
    return {"maps": maps,
            "between_weightings_footprint_difference_pixels": int(
                np.count_nonzero(footprints["NA"] != footprints["R"]))}


def inspect_profile(path):
    header = path.read_text().splitlines()[:5]
    if header[:4] != ["# Galaxy: DDO154", "# Distance: 3.7 Mpc",
                      "# Mean Inclination: 67.9 degree", "# Mean PA: 226.1 degree"]:
        raise ValueError(f"Unexpected geometry in {path}")
    data = np.loadtxt(path)
    if (data.shape != (26, 12) or not np.isfinite(data).all() or np.any(data < 0)
            or not np.array_equal(data[:, 0], np.arange(15, 391, 15))):
        raise ValueError(f"Unexpected entries in {path}")
    drift_rounding = float(np.max(np.abs(np.hypot(data[:, 2], data[:, 4]) - data[:, 6])))
    if drift_rounding > 0.015 or np.any(data[:, [3, 5, 7, 9, 11]] <= 0):
        raise ValueError(f"Circular velocity or uncertainty convention disagrees in {path}")
    return {"rows": len(data), "distance_mpc": 3.7,
            "radius_arcsec": [float(data[0, 0]), float(data[-1, 0])],
            "mean_inclination_deg": 67.9, "mean_pa_deg": 226.1,
            "max_drift_rounding_km_s": drift_rounding}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("littlethings", type=Path)
    args = parser.parse_args()
    report = inspect_maps(args.littlethings / "ddo154")
    report["iorio_2017_ddo154"] = inspect_profile(args.littlethings / "iorio2017/ddo154_onlinetab.txt")
    print(json.dumps(report, indent=2, allow_nan=False))
