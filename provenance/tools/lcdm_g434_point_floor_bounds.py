#!/usr/bin/env python3
"""Bound the original Group 434 leaf corrections from two completed Grammar jobs."""

import json
from math import floor, log10
from pathlib import Path
from struct import Struct

from lcdm_g434_density_floor_summary import LEVELS, MPC_CM, MSUN_G, RHO_CRIT_H2, summarize


RESULTS = Path(__file__).resolve().parents[1] / "results"
READER = RESULTS / "lcdm_g434_density_reader_1595548"
SCALARS = RESULTS / "lcdm_g434_ic_scalars_1595547"
HEADER = Struct("<i3i9fi")


def check_axis(level, width, spacing, offset):
    """Verify one-to-one GRAFIC lookup for every in-bounds complete AMR oct."""
    seen = set()
    for first in range(0, 2**level, 2):
        # Zero-based form of the pinned Fortran INT lookup, including truncation
        # toward zero for centres just outside the low face of a patch.
        pair = [int(((i + 0.5) * spacing - offset) / spacing) for i in (first, first + 1)]
        if min(pair) < 0 or max(pair) >= width:
            continue  # This oct would have emitted the reader's subvolume warning.
        if pair[1] != pair[0] + 1 or not seen.isdisjoint(pair):
            raise ValueError("Two cell centres map to one raw density index")
        seen.update(pair)
    if len(seen) != width:
        raise ValueError("Accepted octs do not cover the input axis")


def density_hashes(directory):
    records = (directory / "selected_inputs.sha256").read_text().splitlines()
    return {name: digest for digest, name in map(str.split, records) if name.endswith("/ic_deltab")}


def half_printed_place(value):
    # The solver uses ES16.8, with eight digits after the leading digit.
    return 0.5 * 10**(floor(log10(abs(value))) - 8)


def main():
    log = (READER / "run.log").read_text()
    legacy = summarize(log, allow_legacy=True)
    if "Some grid are outside initial conditions sub-volume" in log or "Run completed" not in log:
        raise ValueError("Reader domain or completion check failed")
    hashes = density_hashes(READER)
    if hashes != density_hashes(SCALARS) or len(hashes) != len(LEVELS):
        raise ValueError("The reader and raw census used different density fields")
    raw = json.loads((SCALARS / "summary.json").read_text())["levels"]
    # Exact 56-byte GRAFIC headers from the archived point-trace density fields.
    headers = (READER / "point_density_headers.txt").read_text().splitlines()
    if len(headers) != len(LEVELS):
        raise ValueError("Missing original density header")
    levels = []
    for row, line in zip(legacy["levels"], headers):
        level = row["level"]
        name, record = line.split()
        if name != f"./ics/level_{level:03d}/ic_deltab" or name not in hashes:
            raise ValueError("Header level mismatch")
        start, nx, ny, nz, dx, x, y, z, a, om, ol, h0, ob, end = HEADER.unpack(bytes.fromhex(record))
        census = raw[str(level)]
        if (start, end) != (48, 48) or nx * ny * nz != census["cells"] or row["dfact"] != 1.0:
            raise ValueError("Unexpected GRAFIC geometry or initial growth factor")
        if level == LEVELS[0]:
            base_dx = dx
            cosmology = (a, om, ol, h0, ob)
            # The pinned reader sets boxlen_ini / h = 2**levelmin * dxini(levelmin).
            unit = om * RHO_CRIT_H2 * (h0 / 100)**2 * (2**level * dx * MPC_CM)**3 / MSUN_G
        if dx != base_dx * 2**(LEVELS[0] - level) or cosmology != (a, om, ol, h0, ob):
            raise ValueError("Inconsistent multilevel density headers")
        for n, off in zip((nx, ny, nz), (x, y, z)):
            check_axis(level, n, dx, off)
        leaves = row["leaf_floored"]
        if not leaves:
            continue
        raw_minimum = (1 + census["delta_min"]) * ob / om
        if float(f"{raw_minimum:.8e}") != row["minimum"]:
            raise ValueError("The logged active minimum differs from the raw minimum")
        floor_error = half_printed_place(row["floor"])
        floor_lo, floor_hi = row["floor"] - floor_error, row["floor"] + floor_error
        cell_mass_unit = unit * 2**(-3 * level)
        nonpos_max = min(leaves, census["delta_le_minus_one_count"])
        all_floored_are_leaves = leaves == row["active_floored"]
        # Other positive subthreshold cells may be arbitrarily close to the floor.
        lower = 0.
        if all_floored_are_leaves:
            minimum_hi = row["minimum"] + half_printed_place(row["minimum"])
            lower = cell_mass_unit * max(0., floor_lo - minimum_hi)
        upper = cell_mass_unit * (leaves * floor_hi + nonpos_max * max(0., -raw_minimum))
        levels.append(dict(level=level, floored_leaves=leaves,
                           nonpositive_leaves_min=int(all_floored_are_leaves and raw_minimum < 0),
                           nonpositive_leaves_max=nonpos_max, positive_leaves_min=leaves - nonpos_max,
                           added_mass_lower_msun=lower, added_mass_upper_msun=upper))
    report = dict(reader_job=1595548, raw_census_job=1595547, levels=levels,
                  total_added_mass_lower_msun=sum(row["added_mass_lower_msun"] for row in levels),
                  total_added_mass_upper_msun=sum(row["added_mass_upper_msun"] for row in levels))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
