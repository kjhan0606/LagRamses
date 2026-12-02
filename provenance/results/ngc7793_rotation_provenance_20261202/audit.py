#!/usr/bin/env python3
"""Identify the primary rotation-curve entries behind the SPARC NGC 7793 rows."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


HALPHA = "Dicaire2008_T3_Halpha_36cm"
HI = "CarignanPuche1990_T3_HI_pressure_corrected"
RADIAL_TOLERANCE_KPC = 0.012
VELOCITY_TOLERANCE_KM_S = 0.5


def audit(primary, sparc, pilot):
    with primary.open(newline="") as stream:
        observations = [
            (row["source"], float(row["radius_arcsec"]), float(row["velocity_km_s"]),
             float(row["quoted_error_km_s"])) for row in csv.DictReader(stream)
        ]
    with pilot.open(newline="") as stream:
        pilot_radii = {float(row["radius_kpc"]) for row in csv.DictReader(stream)}
    rows = [line.split() for line in sparc.read_text().splitlines() if line.startswith("NGC7793 ")]
    if len(rows) != 46 or len(pilot_radii) != 25 or {float(row[1]) for row in rows} != {3.61}:
        raise ValueError("Unexpected observed radius grid or distance")
    d_kpc = 3610.0

    crosswalk = []
    for row in rows:
        radius, velocity, quoted_error = map(float, row[2:5])
        candidates = []
        for source, arcsec, original_v, original_error in observations:
            physical = d_kpc * math.radians(arcsec / 3600)
            if (abs(radius - physical) <= RADIAL_TOLERANCE_KPC
                    and abs(velocity - original_v) <= VELOCITY_TOLERANCE_KM_S
                    and quoted_error == original_error):
                candidates.append((source, arcsec, physical, original_v))
        if len(candidates) != 1:
            raise ValueError(f"Ambiguous or unmatched SPARC radius {radius}: {candidates}")
        source, arcsec, physical, original_v = candidates[0]
        crosswalk.append({"source": source, "used_in_compiled_pilot": radius in pilot_radii,
                          "sparc_radius_kpc": radius, "primary_radius_arcsec": arcsec,
                          "primary_radius_at_3p61_mpc_kpc": physical,
                          "sparc_speed_km_s": velocity, "primary_speed_km_s": original_v,
                          "shared_quoted_error_km_s": quoted_error})

    by_source = {source: {arcsec: (speed, error) for tag, arcsec, speed, error in observations if tag == source}
                 for source in (HALPHA, HI)}
    alpha, atomic = by_source[HALPHA], by_source[HI]
    comparison = []
    for arcsec in sorted(alpha.keys() & atomic.keys()):
        va, ea = alpha[arcsec]
        vh, eh = atomic[arcsec]
        comparison.append({"radius_arcsec": arcsec, "radius_kpc": d_kpc * math.radians(arcsec / 3600),
                           "halpha_velocity_km_s": va, "halpha_quoted_error_km_s": ea,
                           "hi_velocity_km_s": vh, "hi_quoted_error_km_s": eh,
                           "hi_minus_halpha_km_s": vh - va})
    outer = [row for row in comparison if row["radius_arcsec"] >= 240]
    return {
        "input_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (primary, sparc, pilot)},
        "matched_sparc_rows_by_source": dict(Counter(row["source"] for row in crosswalk)),
        "compiled_pilot_rows_by_source": dict(Counter(row["source"] for row in crosswalk
                                                    if row["used_in_compiled_pilot"])),
        "distance_mpc": d_kpc / 1000,
        "max_radius_difference_kpc": max(abs(r["sparc_radius_kpc"] - r["primary_radius_at_3p61_mpc_kpc"])
                                        for r in crosswalk),
        "speed_rounded_rows": sum(r["sparc_speed_km_s"] != r["primary_speed_km_s"] for r in crosswalk),
        "crosswalk": crosswalk,
        "halpha_and_hi_at_common_angular_radii": comparison,
        "median_hi_minus_halpha_at_240_to_420_arcsec_km_s": median(r["hi_minus_halpha_km_s"] for r in outer),
        "velocity_fall_between_240_and_420_arcsec_km_s": {name: values[240][0] - values[420][0]
                                                           for name, values in by_source.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sparc", type=Path)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = audit(Path(__file__).with_name("primary_curves.csv"), args.sparc, args.pilot)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
