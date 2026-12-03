"""Read actual leaf forces and cell sizes on rings in a cosmological zoom snapshot."""

import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates
from ngc2403_cpu512_radial_holdout import M_PER_KPC


GRID_CHUNK = 200_000


def physical_units(snapshot, epoch, box_mpc_h, h0):
    """Prefer the conversion recorded by the executable at this snapshot."""
    match = re.fullmatch(r"data_(\d+)\.h5", snapshot.name)
    info = snapshot.with_name(f"info_{match[1]}.txt") if match else None
    if info is None or not info.is_file():
        box_kpc = epoch * 1000 * box_mpc_h / (h0 / 100)
        seconds = epoch**2 * (1000 * M_PER_KPC) / (1000 * h0)
        return box_kpc, seconds, "HDF5 cosmology and standard Mpc"
    fields = {}
    keys = {"aexp", "H0", "unit_l", "unit_t"}
    for line in info.read_text().splitlines():
        key, separator, value = line.partition("=")
        key = key.strip()
        if separator and key in keys:
            if key in fields:
                raise ValueError(f"Duplicate snapshot quantity {key} in {info}")
            fields[key] = float(value.replace("D", "E"))
    if fields.keys() != keys or any(not np.isfinite(v) or v <= 0 for v in fields.values()):
        raise ValueError(f"Incomplete or invalid snapshot units in {info}")
    if not np.allclose([fields["aexp"], fields["H0"]], [epoch, h0], rtol=1e-12, atol=0):
        raise ValueError(f"Snapshot epoch or Hubble constant disagrees with {info}")
    velocity_unit_cm_s = 1e7 * box_mpc_h / epoch
    if not np.isclose(fields["unit_l"] / fields["unit_t"], velocity_unit_cm_s, rtol=1e-12, atol=0):
        raise ValueError(f"Recorded units disagree with the cosmological box in {info}")
    return fields["unit_l"] / (100 * M_PER_KPC), fields["unit_t"], str(info.resolve())


def locate_grid_rows(amr, level, parent_cell):
    """Resolve only the queried parent-cell keys, without sorting the whole mesh."""
    nside = 2 ** (level - 1)
    keys, inverse = np.unique(cell_keys(parent_cell, nside), return_inverse=True)
    rows = np.full(len(keys), -1, dtype=np.int64)
    axes = [amr[f"xg_{axis}"] for axis in (1, 2, 3)]
    grids = len(axes[0])
    if any(axis.shape != (grids,) for axis in axes) or amr["son_flag"].shape != (8 * grids,):
        raise ValueError(f"Level {level} has inconsistent oct and child arrays")
    for start in range(0, grids, GRID_CHUNK):
        stop = min(start + GRID_CHUNK, grids)
        centres = np.column_stack([axis[start:stop] for axis in axes])
        if not np.isfinite(centres).all():
            raise ValueError(f"Level {level} has nonfinite oct centres")
        grid_cells = grid_parent_coordinates(centres, level)
        grid_keys = cell_keys(grid_cells, nside)
        matches = np.searchsorted(keys, grid_keys).clip(max=len(keys) - 1)
        found = keys[matches] == grid_keys
        known = matches[found]
        if np.any(rows[known] != -1) or len(np.unique(known)) != len(known):
            raise ValueError(f"Level {level} duplicates a queried oct")
        rows[known] = start + np.flatnonzero(found)
    if np.any(rows < 0):
        raise ValueError(f"Level {level} is missing an oct for at least one sampled point")
    return rows[inverse]


def take_cells(dataset, cell_rows):
    indices, inverse = np.unique(cell_rows, return_inverse=True)
    return np.asarray(dataset[indices])[inverse]


def leaf_forces(handle, points, levelmin, levelmax):
    """Return the storage level, row and acceleration of each sampled leaf."""
    if not 1 <= levelmin <= levelmax <= 22:
        raise ValueError("AMR levels exceed the supported 64-bit coordinate key range")
    level_at_point = np.zeros(len(points), dtype=int)
    row_at_point = np.empty(len(points), dtype=np.int64)
    force_at_point = np.empty((len(points), 3))
    active = np.arange(len(points))
    for level in range(levelmin, levelmax + 1):
        if not len(active):
            break
        amr = handle[f"amr/level_{level}"]
        cells = np.floor(points[active] * 2**level).astype(np.int64)
        grid_rows = locate_grid_rows(amr, level, cells // 2)
        cell_rows = 8 * grid_rows + (cells % 2) @ np.array([1, 2, 4])
        children = take_cells(amr["son_flag"], cell_rows)
        if not np.isin(children, (0, 1)).all():
            raise ValueError(f"Level {level} has an unexpected son flag")
        is_leaf = children == 0
        finished = active[is_leaf]
        if len(finished):
            gravity = handle[f"gravity/level_{level}"]
            axes = [gravity[f"f_{axis}"] for axis in (1, 2, 3)]
            if any(axis.shape != amr["son_flag"].shape for axis in axes):
                raise ValueError(f"Level {level} has inconsistent gravity and mesh arrays")
            force_at_point[finished] = np.column_stack([take_cells(axis, cell_rows[is_leaf]) for axis in axes])
            level_at_point[finished] = level
            row_at_point[finished] = cell_rows[is_leaf]
        active = active[~is_leaf]
    if len(active) or not np.isfinite(force_at_point).all():
        raise ValueError("Missing leaf or nonfinite force in the sampled region")
    return level_at_point, row_at_point, force_at_point


def measure(snapshot, radii, heights, center, normal, azimuths):
    radii, heights, center, normal = map(np.asarray, (radii, heights, center, normal))
    if not (radii.ndim == heights.ndim == 1 and radii.size and heights.size
            and center.shape == normal.shape == (3,)
            and np.all(np.isfinite(radii) & (radii > 0)) and np.isfinite(heights).all()
            and np.all((0 <= center) & (center < 1)) and np.isfinite(normal).all()):
        raise ValueError("Expected finite ring coordinates, positive radii and a centre in [0, 1)")
    normal_length = np.linalg.norm(normal)
    if azimuths < 4 or not 0 < normal_length < np.inf:
        raise ValueError("Use a nonzero disc normal and at least four azimuths")
    normal = normal / normal_length
    e1 = np.cross(np.eye(3)[np.argmin(np.abs(normal))], normal)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    phi = np.arange(azimuths) * (2 * np.pi / azimuths)
    radial = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2
    tangent = np.cross(normal, radial)

    with h5py.File(snapshot, "r") as handle:
        attrs = handle["header"].attrs
        epoch, code_box, box_mpc_h, h0 = [float(np.asarray(attrs[key]).item()) for key in
                                          ("aexp", "boxlen", "boxlen_ini", "h0")]
        if (not np.all(np.isfinite([epoch, code_box, box_mpc_h, h0])) or min(epoch, box_mpc_h, h0) <= 0
                or abs(code_box - 1) > 1e-12 or int(np.asarray(attrs["nboundary"]).item()) != 0):
            raise ValueError("Expected a periodic cosmological unit-box snapshot")
        physical_box_kpc, seconds, unit_source = physical_units(snapshot, epoch, box_mpc_h, h0)
        if np.hypot(radii.max(), np.abs(heights).max()) >= physical_box_kpc / 2:
            raise ValueError("Ring samples must fit within half of the physical box width")
        force_unit_si = physical_box_kpc * M_PER_KPC / seconds**2
        displacement = (radii[None, :, None, None] * radial[None, None, :, :]
                        + heights[:, None, None, None] * normal[None, None, None, :])
        positions = (center + displacement.reshape(-1, 3) / physical_box_kpc) % 1
        positions = np.minimum(positions, np.nextafter(1., 0.))
        levelmin, levelmax = [int(np.asarray(attrs[key]).item()) for key in ("levelmin", "nlevelmax")]
        levels, rows, forces = leaf_forces(handle, np.vstack((center, positions)), levelmin, levelmax)

    shape = (len(heights), len(radii), azimuths)
    leaf_addresses = np.column_stack((levels[1:], rows[1:])).reshape(*shape, 2)
    leaf_levels = leaf_addresses[..., 0]
    center_address = (levels[0], rows[0])
    physical_force = (forces[1:] - forces[0]).reshape(*shape, 3) * force_unit_si
    g_radial = -np.sum(physical_force * radial, axis=-1)
    g_tangent = np.sum(physical_force * tangent, axis=-1)
    rings = []
    for i, height in enumerate(heights):
        for j, radius in enumerate(radii):
            level, count = np.unique(leaf_levels[i, j], return_counts=True)
            addresses = leaf_addresses[i, j]
            _, leaf_counts = np.unique(addresses, axis=0, return_counts=True)
            center_samples = np.count_nonzero(np.all(addresses == center_address, axis=1))
            cell = physical_box_kpc / np.exp2(leaf_levels[i, j])
            inward = float(np.median(g_radial[i, j]))
            speed = float(np.sqrt(radius * M_PER_KPC * inward) / 1000) if inward > 0 else None
            rings.append({
                "radius_physical_kpc": float(radius), "height_physical_kpc": float(height),
                "azimuths_by_leaf_level": {str(k): int(n) for k, n in zip(level, count)},
                "distinct_leaf_cells": len(leaf_counts),
                "max_azimuths_in_one_leaf": int(leaf_counts.max()),
                "azimuths_in_center_leaf": int(center_samples),
                "cell_width_physical_min_median_max_kpc": list(map(float, (cell.min(), np.median(cell), cell.max()))),
                "inward_force_median_m_s2": inward,
                "outward_or_zero_force_azimuths": int(np.count_nonzero(g_radial[i, j] <= 0)),
                "radial_force_rms_about_median_m_s2": float(np.sqrt(np.mean((g_radial[i, j] - inward)**2))),
                "tangential_force_rms_m_s2": float(np.sqrt(np.mean(g_tangent[i, j]**2))),
                "force_equivalent_speed_km_s": speed,
            })
    return {"snapshot": str(snapshot.resolve()), "scale_factor": epoch, "center_box": center.tolist(),
            "unit_source": unit_source, "physical_box_kpc": physical_box_kpc, "time_unit_seconds": seconds,
            "disc_normal": normal.tolist(), "azimuths_per_ring": azimuths, "rings": rings}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--center-box", type=float, nargs=3, required=True)
    parser.add_argument("--normal", type=float, nargs=3, required=True)
    parser.add_argument("--radius-kpc", type=float, nargs="+", required=True)
    parser.add_argument("--height-kpc", type=float, nargs="+", default=(0.,))
    parser.add_argument("--azimuths", type=int, default=64)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = measure(args.snapshot, args.radius_kpc, args.height_kpc, args.center_box, args.normal, args.azimuths)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
