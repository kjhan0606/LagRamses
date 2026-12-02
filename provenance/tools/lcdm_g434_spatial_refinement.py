#!/usr/bin/env python3
"""Measure AMR coverage of the finest and coarser CDM particles in group 434."""

import argparse
import json
from pathlib import Path

from lcdm_g205_spatial_refinement_z49 import analyze


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("snapshot_sha256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = analyze(
        "group434_fixed_map",
        args.snapshot,
        args.snapshot_sha256,
        levels=tuple(range(8, 13)),
        expected_a=0.022,
        mass_fine=(1.0 - 0.0493017 / 0.315) * 2.0 ** -36,
        expected_finest=None,
        expected_total=64_632_422,
        count_coarse=True,
    )
    with args.output.open("x") as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
