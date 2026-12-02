#!/usr/bin/env python3
"""Compare gravity from the measured DDO 154 H I annuli with SPARC Vgas."""

import argparse
import csv
from itertools import groupby, product
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipe, ellipk

G = 4.30091e-6  # kpc (km/s)^2 / Msun
HELIUM_FACTOR = 1.33  # SPARC convention, applied to the H I input only
TAIL_SCALE_KPC = 1.65  # 1.4 arcmin at 4.04 Mpc; outer sensitivity case


def circular_speed_squared(radii, edges, surface_density, height, order, tail):
    """Signed R times inward acceleration; the two sheets carry half the mass each."""
    nodes, weights = leggauss(order)
    left, right = edges[:-1], edges[1:]
    half_width = (right - left)[:, None] / 2
    a = (right + left)[:, None] / 2 + half_width * nodes
    quadrature_weights = half_width * weights
    mass_weights = (surface_density[:, None] * quadrature_weights).ravel()
    a = a.ravel()
    if tail:
        # Preserve the measured rings and continue only beyond the last outer edge.
        start = edges[-1]
        stop = start + 16 * TAIL_SCALE_KPC
        a_tail = (start + stop) / 2 + (stop - start) / 2 * nodes
        sigma_tail = surface_density[-1] * np.exp(-(a_tail - start) / TAIL_SCALE_KPC)
        a = np.concatenate((a, a_tail))
        mass_weights = np.concatenate((mass_weights, sigma_tail * (stop - start) / 2 * weights))

    r = radii[:, None]
    q = (r + a) ** 2 + height ** 2
    d = (r - a) ** 2 + height ** 2
    m = 4 * r * a / q
    kernel = (ellipk(m) - (a * a - r * r + height * height) / d * ellipe(m)) / (np.pi * r * np.sqrt(q))
    return 2 * np.pi * G * 1e6 * HELIUM_FACTOR * radii * (kernel @ (a * mass_weights))


def observations(path):
    rows = [line.split()[1:] for line in path.read_text().splitlines() if line.split()[:1] == ["DDO154"]]
    distance, r, vobs, error, vgas, _, _, _, _ = np.array(rows, dtype=float).T
    keep = (r >= 1) & (vobs > 0) & (error > 0) & (error <= 0.1 * vobs)
    if not np.all(distance == 4.04) or np.count_nonzero(keep) != 10 or not np.all(np.diff(r) > 0):
        raise ValueError("unexpected SPARC DDO 154 radial selection")
    return r[keep], (vgas * np.abs(vgas))[keep]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annuli", type=Path)
    parser.add_argument("sparc", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    radii, reference = observations(args.sparc)

    with args.annuli.open() as handle:
        rows = list(csv.DictReader(handle))

    def geometry(row):
        return row["file"], float(row["inclination_deg"])

    results, cases = [], []
    for (filename, inclination), group in groupby(sorted(rows, key=geometry), key=geometry):
        annuli = sorted(group, key=lambda row: int(row["r_outer_arcsec"]))
        if [int(row["r_outer_arcsec"]) for row in annuli] != list(range(30, 421, 30)):
            raise ValueError(f"incomplete annuli for {filename} at {inclination} degrees")
        if any(abs(float(row["map_area_over_annulus_area"]) - 1) > 0.05 for row in annuli):
            raise ValueError(f"map does not cover the annuli for {filename} at {inclination} degrees")
        edges = np.array([0.0] + [float(row["r_outer_kpc"]) for row in annuli])
        for weighting, height, tail in product(("signed", "positive_clipped"), (0.1, 0.3), (False, True)):
            sigma = np.array([float(row[f"sigma_hi_{weighting}_msun_pc2"]) for row in annuli])
            coarse = circular_speed_squared(radii, edges, sigma, height, 48, tail)
            fine = circular_speed_squared(radii, edges, sigma, height, 96, tail)
            discrepancy = float(np.max(np.abs(fine - coarse)))
            if not np.isfinite(fine).all() or discrepancy > 0.01:
                raise ValueError(f"ring quadrature did not converge: {filename}, {discrepancy}")
            case = {"map": filename, "inclination_deg": inclination, "intensity": weighting,
                    "sheet_height_kpc": height, "exponential_tail": tail}
            cases.append(case | {"max_quadrature_difference_km2_s2": discrepancy,
                                 "rms_sparc_difference_km2_s2": float(np.sqrt(np.mean((fine - reference) ** 2)))})
            results.extend(case | {"radius_kpc": r, "sparc_signed_vgas2_km2_s2": obs,
                                   "map_signed_vgas2_km2_s2": pred}
                           for r, obs, pred in zip(radii, reference, fine))

    if len(cases) != 32:
        raise ValueError("expected two maps and two geometries with eight sensitivity cases each")
    args.output.mkdir()
    with (args.output / "gas_force.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    summary = {
        "scope": "gas-only Newtonian source check; requires neither a dark halo nor a MOND solve",
        "helium_factor": HELIUM_FACTOR,
        "outer_scenarios": f"truncate at 420 arcsec or continue the last measured density with {TAIL_SCALE_KPC} kpc e-folding decay",
        "geometry": "same elliptical annuli as the HI analysis; two sheets model thickness sensitivity",
        "cases": cases,
    }
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
