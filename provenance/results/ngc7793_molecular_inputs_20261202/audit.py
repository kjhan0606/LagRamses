#!/usr/bin/env python3
"""Summarize available spatial and integrated CO constraints for NGC 7793."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def load_clumps(path):
    parser = csv.reader((line for line in path.read_text().splitlines()
                         if line.strip() and not line.startswith("#")), delimiter="\t")
    names = next(parser)
    units = dict(zip(names, next(parser)))
    if units["Mass"] != "10+3Msun" or units["RAJ2000"] != "deg" or units["DEJ2000"] != "deg":
        raise ValueError("Unexpected catalogue units")
    next(parser)  # field separators
    rows = [dict(zip(names, row)) for row in parser]
    if len(rows) != 965 or len({int(row["ID"]) for row in rows}) != 965:
        raise ValueError("Expected all 965 distinct clumps in Finn et al. Table 8")
    return rows


def disk_radius(ra_deg, dec_deg, center_deg, distance_kpc, pa_deg, inc_deg):
    dec, dec0 = math.radians(dec_deg), math.radians(center_deg[1])
    dra = math.radians(ra_deg - center_deg[0])
    projection = math.sin(dec0) * math.sin(dec) + math.cos(dec0) * math.cos(dec) * math.cos(dra)
    east = math.cos(dec) * math.sin(dra) / projection
    north = (math.cos(dec0) * math.sin(dec) - math.sin(dec0) * math.cos(dec) * math.cos(dra)) / projection
    pa, inc = math.radians(pa_deg), math.radians(inc_deg)
    major = east * math.sin(pa) + north * math.cos(pa)
    minor = east * math.cos(pa) - north * math.sin(pa)
    return distance_kpc * math.hypot(major, minor / math.cos(inc))


def radial_summary(clumps, geometry, distance_mpc, inclination_deg):
    scale_mass = 1000 * (distance_mpc / 3.7)**2
    radii_masses = []
    for row in clumps:
        radius = disk_radius(float(row["RAJ2000"]), float(row["DEJ2000"]), geometry["center_deg"],
                             1000 * distance_mpc, geometry["pa_deg"], inclination_deg)
        mass = scale_mass * float(row["Mass"])
        if not math.isfinite(radius) or not math.isfinite(mass) or mass <= 0:
            raise ValueError("Invalid clump geometry or mass")
        radii_masses.append((radius, mass))
    radii_masses.sort()
    total = math.fsum(mass for _, mass in radii_masses)
    bins = []
    for i in range(1 + int(2 * radii_masses[-1][0])):
        lo, hi = i / 2, (i + 1) / 2
        included = [mass for radius, mass in radii_masses if lo <= radius < hi]
        bins.append({"r_lo_kpc": lo, "r_hi_kpc": hi, "clumps": len(included),
                     "detected_clump_mass_msun": math.fsum(included)})
    running = 0.0
    for radius, mass in radii_masses:
        running += mass
        if running >= total / 2:
            half_mass_radius = radius
            break
    return {"inclination_deg": inclination_deg, "clump_mass_msun": total, "half_detected_mass_radius_kpc": half_mass_radius,
            "outermost_detected_clump_kpc": radii_masses[-1][0], "annuli": bins}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("clumps", type=Path)
    ap.add_argument("things_geometry", type=Path)
    ap.add_argument("sparc", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    geometry = json.loads(args.things_geometry.read_text())
    lines = [row for row in args.sparc.read_text().splitlines() if row[:11].strip() == "NGC7793"]
    if len(lines) != 1:
        raise ValueError("Expected one NGC 7793 SPARC catalogue row")
    row = lines[0].split()
    distance, inclination = float(row[2]), float(row[5])
    stellar_luminosity = 1e9 * float(row[7])
    hi = 1e9 * float(row[13])
    clumps = load_clumps(args.clumps)
    phangs_lco = 10**7.23 * (distance / 3.62)**2
    phangs_in_map = (4.35 / 0.65) * phangs_lco
    phangs_whole = 1.34 * phangs_in_map
    result = {
        "input_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (args.clumps, args.things_geometry, args.sparc)},
        "distance_mpc": distance,
        "baseline_sparc_stellar_mass_ml_0p5_msun": 0.5 * stellar_luminosity,
        "sparc_hi_including_helium_msun": 1.33 * hi,
        "phangs_co_luminosity_in_map_k_km_s_pc2": phangs_lco,
        "phangs_molecular_in_map_including_helium_msun": phangs_in_map,
        "phangs_molecular_with_aperture_correction_msun": phangs_whole,
        "phangs_aperture_corrected_molecular_over_sparc_atomic": phangs_whole / (1.33 * hi),
        "phangs_aperture_corrected_fraction_of_sparc_stars_plus_atomic": phangs_whole / (0.5 * stellar_luminosity + 1.33 * hi),
        "legus_field_mass_including_helium_msun": 1.4e7 * (distance / 3.7)**2,
        "finn_clump_count": len(clumps),
        "things_center_deg": geometry["center_deg"],
        "things_position_angle_deg": geometry["pa_deg"],
        "clumps_things_inclination": radial_summary(clumps, geometry, distance, geometry["inclination_deg"]),
        "clumps_sparc_inclination": radial_summary(clumps, geometry, distance, inclination),
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
