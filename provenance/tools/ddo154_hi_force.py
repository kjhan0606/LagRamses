#!/usr/bin/env python3
"""Compare DDO 154 radial H I source models with SPARC Vgas."""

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
SPARC_DISTANCE_MPC = 4.04
KPC_PER_ARCSEC = SPARC_DISTANCE_MPC * 1000.0 * np.pi / (180.0 * 3600.0)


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
    if not np.all(distance == SPARC_DISTANCE_MPC) or np.count_nonzero(keep) != 10 or not np.all(np.diff(r) > 0):
        raise ValueError("unexpected SPARC DDO 154 radial selection")
    return r[keep], (vgas * np.abs(vgas))[keep], vobs[keep], error[keep]


def original_angular_radii(path, vobs, errors):
    """Locate the same velocity/error pairs in the original 1989 table."""
    values = np.loadtxt(path, delimiter=",", skiprows=1)
    if (values.shape != (13, 3) or not np.isfinite(values).all()
            or not np.array_equal(values[:, 0], np.arange(30, 391, 30))):
        raise ValueError(f"Original DDO 154 angular-radius table is invalid: {path}")
    reported = np.column_stack((vobs, errors))
    match = np.all(values[None, :, 1:] == reported[:, None, :], axis=2)
    indices = np.argmax(match, axis=1)
    if not np.all(match.sum(axis=1) == 1) or np.any(np.diff(indices) <= 0):
        raise ValueError("The DDO 154 velocity/error pairs do not match the original rows uniquely")
    return values[indices, 0] * KPC_PER_ARCSEC


def force_case(radii, reference, edges, sigma, case):
    height = case["sheet_height_kpc"]
    tail = case["exponential_tail"]
    coarse = circular_speed_squared(radii, edges, sigma, height, 48, tail)
    fine = circular_speed_squared(radii, edges, sigma, height, 96, tail)
    discrepancy = float(np.max(np.abs(fine - coarse)))
    if not np.isfinite(fine).all() or discrepancy > 0.01:
        raise ValueError(f"ring quadrature did not converge: {case}, {discrepancy}")
    metrics = case | {
        "max_quadrature_difference_km2_s2": discrepancy,
        "rms_sparc_difference_km2_s2": float(np.sqrt(np.mean((fine - reference) ** 2))),
    }
    rows = [
        case | {"radius_kpc": r, "sparc_signed_vgas2_km2_s2": obs, "map_signed_vgas2_km2_s2": pred}
        for r, obs, pred in zip(radii, reference, fine)
    ]
    return metrics, rows


def iorio_profile(path):
    table = np.loadtxt(path)
    if (table.shape != (26, 12) or not np.isfinite(table).all()
            or not np.array_equal(table[:, 0], np.arange(15, 391, 15))
            or np.any(table[:, 6] <= 0) or np.any(table[:, 7] <= 0)
            or np.any(table[:, 10] < 0)):
        raise ValueError(f"unexpected Iorio et al. DDO 154 profile: {path}")
    angle = table[:, 0]
    step = angle[1] - angle[0]
    # The tabulated radii are ring centres. Extend the innermost density
    # to the centre and use midpoint boundaries for the measured annuli.
    edges = np.r_[0, (angle[:-1] + angle[1:]) / 2, angle[-1] + step / 2]
    return edges * KPC_PER_ARCSEC, table[:, 10], angle * KPC_PER_ARCSEC, table[:, 6], table[:, 7]


def kinematic_comparison(radii, sparc_speed, sparc_error, iorio_radii, iorio_speed, iorio_error):
    if radii[0] < iorio_radii[0] or radii[-1] > iorio_radii[-1]:
        raise ValueError("selected SPARC radii extend beyond the Iorio profile")
    interpolated = np.interp(radii, iorio_radii, iorio_speed)
    right = np.searchsorted(iorio_radii, radii, side="left")
    left = np.maximum(0, right - 1)
    return [
        {"radius_kpc": r, "sparc_vobs_km_s": sparc_v, "sparc_error_km_s": sparc_e,
         "iorio_vc_interpolated_km_s": fit, "iorio_vc_minus_sparc_vobs_km_s": fit - sparc_v,
         "iorio_left_radius_kpc": iorio_radii[lo], "iorio_left_error_km_s": iorio_error[lo],
         "iorio_right_radius_kpc": iorio_radii[hi], "iorio_right_error_km_s": iorio_error[hi]}
        for r, sparc_v, sparc_e, fit, lo, hi in zip(radii, sparc_speed, sparc_error, interpolated, left, right)
    ]


def write_csv(path, rows):
    with path.open("x", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annuli", type=Path)
    parser.add_argument("sparc", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--iorio", type=Path, help="Iorio et al. DDO 154 online table")
    parser.add_argument("--angular-radii", type=Path, help="Carignan & Beaulieu Table 6")
    args = parser.parse_args()
    if args.angular_radii and not args.iorio:
        parser.error("--angular-radii requires --iorio")
    radii, reference, speeds, errors = observations(args.sparc)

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
            case = {"map": filename, "inclination_deg": inclination, "intensity": weighting,
                    "sheet_height_kpc": height, "exponential_tail": tail}
            metrics, force_rows = force_case(radii, reference, edges, sigma, case)
            cases.append(metrics)
            results.extend(force_rows)

    if len(cases) != 32:
        raise ValueError("expected two maps and two geometries with eight sensitivity cases each")
    summary = {
        "scope": "gas-only Newtonian source check; requires neither a dark halo nor a MOND solve",
        "helium_factor": HELIUM_FACTOR,
        "outer_scenarios": f"truncate at 420 arcsec or continue the last measured density with {TAIL_SCALE_KPC} kpc e-folding decay",
        "geometry": "same elliptical annuli as the HI analysis; two sheets model thickness sensitivity",
        "cases": cases,
    }
    if args.iorio:
        edges, sigma, iorio_radii, iorio_speed, iorio_error = iorio_profile(args.iorio)
        rotation_rows = kinematic_comparison(radii, speeds, errors, iorio_radii, iorio_speed, iorio_error)
        for height, tail in product((0.1, 0.3), (False, True)):
            case = {"map": "Iorio2017", "inclination_deg": 67.9, "intensity": "published",
                    "sheet_height_kpc": height, "exponential_tail": tail}
            metrics, force_rows = force_case(radii, reference, edges, sigma, case)
            cases.append(metrics)
            results.extend(force_rows)
        summary["iorio_2017"] = {
            "distance_mpc": SPARC_DISTANCE_MPC,
            "h_i_profile": "published intrinsic surface density; piecewise constant within midpoint annuli",
            "inner_extension": "extend the first-ring density inward from 7.5 arcsec to the centre",
            "outer_edge_kpc": float(edges[-1]),
            "outer_scenarios": "truncate at 397.5 arcsec or continue with the same exponential scale as the maps",
            "rotation_scope": "Iorio Vc interpolated to SPARC radii; no joint likelihood or interpolated errors",
            "rms_rotation_difference_km_s": float(np.sqrt(np.mean(
                [row["iorio_vc_minus_sparc_vobs_km_s"] ** 2 for row in rotation_rows]
            ))),
        }
        if args.angular_radii:
            original = original_angular_radii(args.angular_radii, speeds, errors)
            original_rows = kinematic_comparison(original, speeds, errors, iorio_radii, iorio_speed, iorio_error)
            rotation_rows = (
                [{"radius_source": "SPARC_catalogue"} | row for row in rotation_rows]
                + [{"radius_source": "Carignan_Beaulieu_1989"} | row for row in original_rows]
            )
            summary["iorio_2017"]["original_radius_rms_rotation_difference_km_s"] = float(np.sqrt(
                np.mean([row["iorio_vc_minus_sparc_vobs_km_s"] ** 2 for row in original_rows])
            ))
    args.output.mkdir()
    write_csv(args.output / "gas_force.csv", results)
    if args.iorio:
        write_csv(args.output / "observed_rotation_comparison.csv", rotation_rows)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
