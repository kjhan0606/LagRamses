#!/usr/bin/env python3
"""Measure Group 434 GRAFIC field differences at fixed white noise."""

import argparse
from contextlib import ExitStack
import json
import math
from pathlib import Path
import struct

import numpy as np
from scipy.io import FortranFile


FIELDS = (
    "ic_deltab", "ic_pvar_00001", "ic_velbx", "ic_velby", "ic_velbz",
    "ic_velcx", "ic_velcy", "ic_velcz", "ic_poscx", "ic_poscy", "ic_poscz",
)
# The left-hand realization supplies the reference norm.
PAIRS = {
    "archived_four_vs_replayed_old_four": (0, 1),
    "replayed_old_four_vs_fixed_four": (1, 2),
    "fixed_one_vs_fixed_four": (3, 2),
}


def open_field(stack, path):
    stream = stack.enter_context(FortranFile(path, "r", header_dtype="<u4"))
    header = stream.read_record("u1").tobytes()
    if len(header) != 48:
        raise ValueError(f"Expected a 48-byte GRAFIC2 header in {path}")
    nx, ny, nz, *scalars = struct.unpack("<3i9f", header)
    if min(nx, ny, nz) <= 0 or max(nx, ny, nz) > 4096 or not np.isfinite(scalars).all():
        raise ValueError(f"Invalid GRAFIC2 header in {path}")
    size = 56 + nz * (8 + 4 * nx * ny)
    if path.stat().st_size != size:
        raise ValueError(f"Unexpected record extent in {path}")
    return stream, header, (nx, ny, nz)


def read_plane(stream, cells, path):
    values = stream.read_reals("<f4")
    if values.size != cells or not np.isfinite(values).all():
        raise ValueError(f"Invalid data plane in {path}")
    return values


class FieldDifference:
    def __init__(self):
        self.cells = 0
        self.bits_changed = 0
        self.squared_difference = 0.0
        self.squared_reference = 0.0
        self.max_abs_change = 0.0
        self.newly_nonpositive_density = 0
        self.no_longer_nonpositive_density = 0

    def add(self, reference, other, density):
        if not reference.size:
            return
        self.cells += reference.size
        self.bits_changed += int(np.count_nonzero(reference.view("<u4") != other.view("<u4")))
        delta = other.astype(np.float64) - reference
        self.squared_difference += float(np.dot(delta, delta))
        ref64 = reference.astype(np.float64)
        self.squared_reference += float(np.dot(ref64, ref64))
        self.max_abs_change = max(self.max_abs_change, float(np.max(np.abs(delta))))
        if density:
            self.newly_nonpositive_density += int(np.count_nonzero((reference > -1) & (other <= -1)))
            self.no_longer_nonpositive_density += int(np.count_nonzero((reference <= -1) & (other > -1)))

    def report(self, density):
        result = {
            "cells": self.cells,
            "float32_bits_changed": self.bits_changed,
            "rms_change": math.sqrt(self.squared_difference / self.cells) if self.cells else None,
            "relative_l2": math.sqrt(self.squared_difference / self.squared_reference)
            if self.squared_reference else None,
            "max_abs_change": self.max_abs_change if self.cells else None,
        }
        if density:
            result.update(newly_nonpositive_density=self.newly_nonpositive_density,
                          no_longer_nonpositive_density=self.no_longer_nonpositive_density)
        return result


def compare_level(directories):
    masks = [directory / "ic_refmap" for directory in directories]
    with ExitStack() as stack:
        streams, headers, shapes = zip(*(open_field(stack, path) for path in masks))
        if len(set(headers)) != 1:
            raise ValueError(f"Refinement headers disagree: {masks}")
        mask_header = headers[0]
        nx, ny, nz = shapes[0]
        cells_in_plane = nx * ny
        selected = []
        for _ in range(nz):
            planes = [read_plane(stream, cells_in_plane, path) for stream, path in zip(streams, masks)]
            mask = planes[0] == 1
            if not np.all(mask | (planes[0] == 0)) or any(
                not np.array_equal(plane, planes[0]) for plane in planes[1:]
            ):
                raise ValueError(f"Refinement arrays disagree or are nonbinary: {masks}")
            selected.append(np.flatnonzero(mask))

    fields = {}
    for field in FIELDS:
        paths = [directory / field for directory in directories]
        density = field == "ic_deltab"
        accumulators = {name: (FieldDifference(), FieldDifference()) for name in PAIRS}
        with ExitStack() as stack:
            streams, headers, _ = zip(*(open_field(stack, path) for path in paths))
            if any(header != mask_header for header in headers):
                raise ValueError(f"Field headers disagree: {paths}")
            for indices in selected:
                planes = [read_plane(stream, cells_in_plane, path) for stream, path in zip(streams, paths)]
                for name, (left, right) in PAIRS.items():
                    all_cells, active_cells = accumulators[name]
                    all_cells.add(planes[left], planes[right], density)
                    active_cells.add(planes[left][indices], planes[right][indices], density)
        fields[field] = {
            name: {"all_cells": all_cells.report(density), "refmap_one_cells": active_cells.report(density)}
            for name, (all_cells, active_cells) in accumulators.items()
        }
    return {"shape_xyz": [nx, ny, nz], "refmap_one_count": sum(indices.size for indices in selected),
            "mask_equal": True, "fields": fields}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archived", type=Path)
    parser.add_argument("old_four", type=Path)
    parser.add_argument("fixed_four", type=Path)
    parser.add_argument("fixed_one", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    roots = [args.archived, args.old_four, args.fixed_four, args.fixed_one]
    report = {
        "inputs": dict(zip(("archived_four", "old_four", "fixed_four", "fixed_one"), map(str, roots))),
        "scope": "raw GRAFIC2 values and same-level refmap, independent of AMR leaf assignment",
        "levels": {
            str(level): compare_level([root / "ics" / f"level_{level:03d}" for root in roots])
            for level in range(8, 13)
        },
    }
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
