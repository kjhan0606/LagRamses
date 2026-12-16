"""Compare native level-8 GRAFIC baryon velocities in the common zoom mask."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import FortranFile

from g434_matched_density import grafic_density
from g434_matched_thermal import N, refmap


def velocity(path, registration, density_header):
    with FortranFile(path, "r") as stream:
        raw = stream.read_record(np.uint8)
        if raw.size != 48 or tuple(raw[:12].view("<i4")) != (N, N, N):
            raise ValueError(f"Unexpected velocity geometry in {path}")
        np.testing.assert_array_equal(raw[12:32].view("<f4"), registration)
        om, _, h0, ob = raw[32:].view("<f4")
        np.testing.assert_allclose([om, h0, ob], [
            density_header["omega_m"], density_header["h0"], density_header["omega_b"]
        ], rtol=2.e-6, atol=0)
        values = np.empty((N, N, N), dtype=np.float32)
        for plane in values:
            plane[:] = stream.read_reals("<f4").reshape(N, N)
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite velocity in {path}")
    return values.T


def measure(root, mask, registration):
    delta, header = grafic_density(root / "ic_deltab")
    density = 1 + delta
    if np.any(density <= 0):
        raise ValueError("Nonpositive density in the GRAFIC parent gas")
    weights = [density[region] for region in (mask, ~mask)]
    means = np.empty((3, 2))
    second_moments = np.empty_like(means)
    for i, axis in enumerate("xyz"):
        field = velocity(root / f"ic_velb{axis}", registration, header)
        for j, (region, weight) in enumerate(zip((mask, ~mask), weights, strict=True)):
            speed = field[region].astype(np.float64)
            means[i, j] = np.average(speed, weights=weight)
            second_moments[i, j] = np.average(speed**2, weights=weight)
    return {
        region: dict(bulk_kms=means[:, j].tolist(),
                     rms_kms=float(np.sqrt(second_moments[:, j].sum())),
                     rms_about_bulk_kms=float(np.sqrt((second_moments[:, j] - means[:, j]**2).sum())))
        for j, region in enumerate(("initial_zoom_mask", "unmarked"))
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm", "qumond", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    lcdm, geometry = refmap(args.lcdm / "ic_refmap")
    qumond, comparison = refmap(args.qumond / "ic_refmap")
    np.testing.assert_array_equal(geometry, comparison)
    mask = (lcdm != 0) & (qumond != 0)
    if int(mask.sum()) != 15116:
        raise ValueError("Initial zoom intersection changed")
    result = {
        "level": 8,
        "mask_cells": int(mask.sum()),
        "aexp": float(geometry[-1]),
        "velocity_input": "GRAFIC parent baryon peculiar velocity, km/s",
        "LCDM": measure(args.lcdm, mask, geometry),
        "QUMOND": measure(args.qumond, mask, geometry),
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
