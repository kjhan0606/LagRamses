#!/usr/bin/env python3
"""Measure AMR coverage of the finest and coarser CDM particles in group 434."""

import argparse
import hashlib
import json
from pathlib import Path
import re

from lcdm_g205_spatial_refinement_z49 import analyze


LEVELS = tuple(range(8, 13))
REFERENCE_LOG = Path(__file__).resolve().parents[1] / "results/lcdm_g434_density_reader_1595548/run.log"
REFERENCE_SHA256 = "c353b75be3cb4bdb0b8a876151fc3019454cab872e113f7387c7cdafcce5a098"


def initial_mass_counts(log):
    before, header, remaining = log.partition("Initial mesh structure")
    mesh, end, _ = remaining.partition("Starting time integration")
    if not header or not end:
        raise ValueError("Missing initial mesh before the first coarse step")
    grids = {int(level): int(count) for level, count in
             re.findall(r"^\s*Level\s+(\d+) has\s+(\d+) grids", mesh, re.MULTILINE)}
    if not all(level in grids for level in LEVELS) or max(grids) != LEVELS[-1]:
        raise ValueError("Incomplete initial level 8–12 mesh")
    # A child oct replaces one cell of its parent. The reader seeds one CDM
    # particle on every initial leaf before displacing and redistributing it.
    counts = {level: 8 * grids[level] - grids.get(level + 1, 0) for level in LEVELS}
    ranks = [(int(rank), int(count)) for count, rank in re.findall(
        r"^\s*npart=\s*(\d+)\s*/\s*\d+\s+for PE=\s*(\d+)", before, re.MULTILINE)]
    if (sorted(rank for rank, _ in ranks) != list(range(1, 9))
            or min(counts.values()) < 0 or sum(counts.values()) != sum(n for _, n in ranks)
            or sum(n * 8**(LEVELS[-1] - level) for level, n in counts.items()) != 8**LEVELS[-1]):
        raise ValueError("Initial leaf volumes or eight-rank particle census do not close")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("snapshot_sha256")
    parser.add_argument("output", type=Path)
    parser.add_argument("--initial-log", type=Path, default=REFERENCE_LOG,
                        help="Archived initialization log from the same point-trace ICs (job 1595548)")
    args = parser.parse_args()
    raw_log = args.initial_log.read_bytes()
    if hashlib.sha256(raw_log).hexdigest() != REFERENCE_SHA256:
        raise ValueError("Group 434 point-trace initialization log checksum mismatch")
    expected = initial_mass_counts(raw_log.decode())
    result = analyze(
        "group434_fixed_map",
        args.snapshot,
        args.snapshot_sha256,
        levels=LEVELS,
        expected_a=0.022,
        mass_fine=(1.0 - 0.0493017 / 0.315) * 2.0 ** -36,
        expected_finest=expected[LEVELS[-1]],
        expected_total=sum(expected.values()),
        count_coarse=True,
        expected_mass_counts=expected,
    )
    result["initial_mesh_log_sha256"] = REFERENCE_SHA256
    with args.output.open("x") as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
