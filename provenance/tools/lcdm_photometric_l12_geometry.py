#!/usr/bin/env python3
"""Check traced-region coverage and the generated GRAFIC fields."""

import argparse
import configparser
from contextlib import ExitStack
import json
import re
import struct
from pathlib import Path

import numpy as np
from scipy.io import FortranFile


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=Path)
parser.add_argument("group", type=int)
parser.add_argument("expected_points", type=int)
parser.add_argument("--redshift", type=int, choices=(49, 99), default=49)
parser.add_argument("--output", type=Path)
args = parser.parse_args()
root, group, expected_points = args.root, args.group, args.expected_points
candidate_dir = root / f"g{group}"
config = configparser.ConfigParser(interpolation=None)
if not config.read(candidate_dir / "music.conf"):
    raise ValueError("Missing effective MUSIC configuration")
if config.getfloat("setup", "zstart") != args.redshift:
    raise ValueError("MUSIC configuration differs from the requested initial redshift")
levelmin = config.getint("setup", "levelmin")
levelmax = config.getint("setup", "levelmax")
if levelmin != 8 or levelmax < levelmin:
    raise ValueError("Unexpected level range")
points = np.loadtxt(candidate_dir / "points.txt")
if points.shape != (expected_points, 3) or not np.isfinite(points).all():
    raise ValueError("Unexpected point array")
if np.any(points < 0) or np.any(points >= 1):
    raise ValueError("Trace points must lie inside the periodic parent box")
cells = np.floor(points * 256).astype(np.int64)
if len(np.unique(cells, axis=0)) != len(cells):
    raise ValueError("Duplicate parent-grid trace cells")

log = (root / "music.log").read_text(errors="replace")
matches = re.findall(
    r"Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)", log
)
if len(matches) != 1:
    raise ValueError("MUSIC must report exactly one integer domain shift")
shift = np.asarray(matches[0], dtype=np.int64)
registered = (cells + shift) % 256

fields = (
    "ic_refmap", "ic_deltab", "ic_velbx", "ic_velby", "ic_velbz",
    "ic_poscx", "ic_poscy", "ic_poscz", "ic_velcx", "ic_velcy",
    "ic_velcz", "ic_pvar_00001",
)
expected_cosmology = np.array([1 / (1 + args.redshift), 0.315, 0.685, 67.36, 0.0493017])
cosmology_atol = np.array([1.0e-6, 2.0e-6, 2.0e-6, 1.0e-3, 2.0e-6])


def read_header(stream, path):
    raw = stream.read_record(np.uint8).tobytes()
    if len(raw) != 48:
        raise ValueError(f"Unexpected GRAFIC header length in {path}")
    header = struct.unpack("<3i9f", raw)
    if any(dimension <= 0 or dimension > 4096 for dimension in header[:3]):
        raise ValueError(f"Unexpected GRAFIC dimensions in {path}")
    if not np.allclose(header[7:12], expected_cosmology, rtol=0, atol=cosmology_atol):
        raise ValueError(f"Unexpected cosmology in {path}")
    return header


def read_plane(stream, nx, ny, path):
    plane = stream.read_reals(np.float32)
    if plane.size != nx * ny or not np.isfinite(plane).all():
        raise ValueError(f"Invalid data plane in {path}")
    return plane.reshape(ny, nx)


def update_extrema(limit, data):
    limit["min"] = min(limit["min"], float(data.min()))
    limit["max"] = max(limit["max"], float(data.max()))


def add_density_counts(stats, delta):
    stats["delta_le_minus_one_count"] += int(np.count_nonzero(delta <= -1))
    # Compare in float64 as the reader promotes the float32 input to double.
    low = delta.astype(np.float64)
    low = low[low < -0.9]
    stats["below_tenth_background_count"] += low.size
    stats["deficit_sum_background_cell_units"] += float(np.sum(-0.9 - low))


def scan_fields(directory, trace):
    paths = {field: directory / field for field in fields}
    stats = {field: {"min": float("inf"), "max": float("-inf")} for field in fields}
    stats["ic_refmap"].update(one_count=0, trace_cells_covered=0)
    counts = dict(delta_le_minus_one_count=0, below_tenth_background_count=0,
                  deficit_sum_background_cell_units=0.0)
    stats["ic_deltab"].update(counts)
    density_marked = dict(stats["ic_deltab"])
    velocity_names = ("baryon_speed_km_s", "cdm_speed_km_s", "baryon_cdm_relative_speed_km_s")
    sum_squares = np.zeros(3, dtype=np.float64)
    max_squares = np.zeros(3, dtype=np.float64)

    with ExitStack() as stack:
        streams = {name: stack.enter_context(FortranFile(path, "r")) for name, path in paths.items()}
        headers = {name: read_header(streams[name], path) for name, path in paths.items()}
        if len(set(headers.values())) != 1:
            raise ValueError(f"Field headers differ in {directory}")
        nx, ny, nz = headers["ic_refmap"][:3]
        for z in range(nz):
            mask = read_plane(streams["ic_refmap"], nx, ny, paths["ic_refmap"])
            selected = mask == 1
            if not np.all((mask == 0) | selected):
                raise ValueError(f"Nonbinary refinement mask in {paths['ic_refmap']}")
            update_extrema(stats["ic_refmap"], mask)
            count = int(np.count_nonzero(selected))
            stats["ic_refmap"]["one_count"] += count
            if trace is not None:
                in_plane = trace[trace[:, 2] == z]
                stats["ic_refmap"]["trace_cells_covered"] += int(selected[in_plane[:, 1], in_plane[:, 0]].sum())

            components = {}
            for name in fields[1:]:
                plane = read_plane(streams[name], nx, ny, paths[name])
                update_extrema(stats[name], plane)
                if name == "ic_deltab":
                    add_density_counts(stats[name], plane)
                    if count:
                        marked = plane[selected]
                        update_extrema(density_marked, marked)
                        add_density_counts(density_marked, marked)
                elif count and name.startswith("ic_vel"):
                    components[name] = plane[selected].astype(np.float64)

            if count:
                baryon = np.stack([components[f"ic_velb{axis}"] for axis in "xyz"])
                cdm = np.stack([components[f"ic_velc{axis}"] for axis in "xyz"])
                for i, velocity in enumerate((baryon, cdm, baryon - cdm)):
                    speed_squared = np.einsum("ij,ij->j", velocity, velocity)
                    sum_squares[i] += speed_squared.sum()
                    max_squares[i] = max(max_squares[i], speed_squared.max())

    active = stats["ic_refmap"]["one_count"]
    if not active:
        raise ValueError(f"Empty refinement mask in {directory}")
    if trace is None:
        del stats["ic_refmap"]["trace_cells_covered"]
    velocities_marked = {
        name: {"rms": float(np.sqrt(total / active)), "max": float(np.sqrt(maximum))}
        for name, total, maximum in zip(velocity_names, sum_squares, max_squares)
    }
    return {"shape_xyz": [nx, ny, nz], "fields": stats, "refmap_marked_fields": {
        "cell_count": active, "ic_deltab": density_marked, **velocities_marked,
    }}


levels = {}
for level in range(levelmin, levelmax + 1):
    result = scan_fields(root / "ics" / f"level_{level:03d}", registered if level == 8 else None)
    if level == 8:
        if result["shape_xyz"] != [256, 256, 256]:
            raise ValueError("Unexpected base grid")
        if result["fields"]["ic_refmap"]["trace_cells_covered"] != len(cells):
            raise ValueError("Base refinement mask does not cover all trace points")
    levels[str(level)] = result

report = {
    "status": "GRAFIC_GEOMETRY_AND_FINITE_FIELDS_CHECKED",
    "candidate_group": group,
    "initial_redshift": args.redshift,
    "domain_shift_base_cells_xyz": shift.tolist(),
    "traced_parent_cells": len(cells),
    "levels": levels,
    "scope": (
        "The field statistics cover full arrays, and the marked statistics apply the same-level GRAFIC mask. "
        "Both precede the RAMSES hierarchy construction and hydro initialization. "
        "Power normalization, evolved halo membership and contamination require additional checks."
    ),
}
(args.output or root / "geometry_audit.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
print(json.dumps(report, indent=2, allow_nan=False))
