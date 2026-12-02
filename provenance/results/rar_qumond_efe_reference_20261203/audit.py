#!/usr/bin/env python3
"""Screen the observed acceleration range and verify a periodic QUMOND external-field reference."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from analyze_qumond_spherical_reference import FOURPI, discrete_reference


A0_SI = 1.2e-10
KPC_METRES = 3.085677581491367e19
GALAXIES = ("DDO154", "NGC2403", "NGC2976", "NGC3198", "NGC7793")
# Chae et al. (2021) Table 3. Values are log10 of the Newtonian environmental acceleration in units of a0.
ENVIRONMENT = {
    "DDO154": {"max_clustering": (-2.166, 0.344), "no_clustering": (-3.052, 0.383)},
    "NGC3198": {"max_clustering": (-2.335, 0.317), "no_clustering": (-3.248, 0.376)},
}


def observed_range(sparc):
    selected = {name: [] for name in GALAXIES}
    for line in sparc.read_text().splitlines():
        row = line.split()
        if not row or row[0] not in selected:
            continue
        radius, speed, error, gas, disk, bulge = map(float, row[2:8])
        baryon_speed_squared = math.copysign(gas**2, gas) + 0.5 * disk**2 + 0.7 * bulge**2
        if radius >= 1 and speed > 0 and 0 < error / speed <= 0.1 and baryon_speed_squared > 0:
            selected[row[0]].append((radius, 1e6 * baryon_speed_squared / (radius * KPC_METRES * A0_SI)))

    result = {}
    for name, samples in selected.items():
        radius, acceleration = min(samples, key=lambda row: row[1])
        ratios = {}
        for scenario, (dex, error) in ENVIRONMENT.get(name, {}).items():
            value = 10**dex
            ratios[scenario] = {"log10_external_over_a0": dex, "error_dex": error,
                                "external_over_minimum_internal": value / acceleration,
                                "external_at_upper_published_error_over_minimum_internal": 10**(dex + error) / acceleration}
        result[name] = {"retained_radii": len(samples), "minimum_internal_over_a0": acceleration,
                        "radius_of_minimum_kpc": radius, "published_environment": ratios}
    return result


def plane_reference(cells, e, angle_deg):
    coordinate = (np.arange(cells) + 0.5) / cells
    phase = 2 * np.pi * (coordinate[:, None, None] + coordinate[None, :, None])
    direction = np.array([1.0, 1.0, 0.0]) / math.sqrt(2)
    angle = math.radians(angle_deg)
    external = e * (math.cos(angle) * direction + math.sin(angle) * np.array([0, 0, 1]))
    wave_number = 2 * np.pi * math.sqrt(2)
    internal = 0.02 * e * np.sin(phase)
    density = np.broadcast_to(-0.02 * e * wave_number * np.cos(phase) / FOURPI, (cells,) * 3)
    _, numerical = discrete_reference(density, 1 / cells, 1.0, external)

    parallel = internal + e * math.cos(angle)
    total = np.hypot(parallel, e * math.sin(angle))
    longitudinal_force = 0.5 * (1 + np.sqrt(1 + 4 / total)) * parallel
    longitudinal_force -= longitudinal_force.mean()
    exact = np.broadcast_to(direction[:, None, None, None] * longitudinal_force, numerical.shape)
    nu_ext = 0.5 * (1 + math.sqrt(1 + 4 / e))
    derivative = -1 / (nu_ext * e * math.sqrt(1 + 4 / e))
    linear_gain = nu_ext * (1 + derivative * math.cos(angle)**2)
    return {
        "cells_per_axis": cells, "angle_deg": angle_deg, "external_over_a0": e,
        "linear_longitudinal_gain": linear_gain,
        "exact_first_harmonic_gain": float(np.sum(longitudinal_force * internal) / np.sum(internal**2)),
        "relative_l2_of_fft_force_vs_continuum": float(np.linalg.norm(numerical - exact) / np.linalg.norm(exact)),
    }


def verify_reference(planes):
    density = np.random.default_rng(64).normal(size=(8,) * 3)
    implicit_zero = discrete_reference(density, 1 / 8, 1.0)
    explicit_zero = discrete_reference(density, 1 / 8, 1.0, np.zeros(3))
    if any(not np.array_equal(first, second) for first, second in zip(implicit_zero, explicit_zero)):
        raise ValueError("Explicit zero changes the isolated reference force")
    for angle in (0, 45, 90):
        cases = [case for case in planes if case["angle_deg"] == angle]
        errors = [case["relative_l2_of_fft_force_vs_continuum"] for case in cases]
        if not errors[-1] < 0.006 or not all(3.5 < first / second < 4.5 for first, second in zip(errors, errors[1:])):
            raise ValueError(f"Force reference did not converge at angle {angle}: {errors}")
        case = cases[-1]
        if abs(case["exact_first_harmonic_gain"] / case["linear_longitudinal_gain"] - 1) >= 0.001:
            raise ValueError(f"Harmonic gain differs from the linear limit at angle {angle}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sparc", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    e = 10**ENVIRONMENT["DDO154"]["max_clustering"][0]
    planes = [plane_reference(n, e, angle) for angle in (0, 45, 90) for n in (16, 32, 64)]
    result = {
        "sparc_sha256": hashlib.sha256(args.sparc.read_bytes()).hexdigest(),
        "external_field_source": "Chae et al. (2021) ApJ 921, 104, Table 3, doi:10.3847/1538-4357/ac1bba",
        "observed_ranges": observed_range(args.sparc),
        "periodic_single_mode_reference": planes,
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    verify_reference(planes)


if __name__ == "__main__":
    main()
