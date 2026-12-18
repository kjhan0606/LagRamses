#!/usr/bin/env python3
"""Map finest-mass particle positions to the deepest actual AMR grid level."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

LEVELS = tuple(range(8, 12))
CHILD_BITS = np.asarray(
    [[(child >> axis) & 1 for axis in range(3)] for child in range(8)],
    dtype=np.int64,
)
MASS_FINE = (1.0 - 0.0493017 / 0.315) * 2.0**-33
EXPECTED_A = 0.02


def cell_keys(xyz, nside):
    xyz = np.asarray(xyz, dtype=np.int64)
    return (xyz[:, 0] * nside + xyz[:, 1]) * nside + xyz[:, 2]


def grid_parent_coordinates(grid_centres, level):
    nside = 2 ** (level - 1)
    lattice = grid_centres * nside - 0.5
    rounded = np.rint(lattice)
    if np.max(np.abs(lattice - rounded), initial=0.0) > 1e-7:
        raise ValueError(f"level {level}: unexpected grid-centre convention")
    return rounded.astype(np.int64) % nside


def read_grid_keys(handle, level):
    group = handle[f"amr/level_{level}"]
    centres = np.column_stack([group[f"xg_{axis}"][:] for axis in (1, 2, 3)])
    parent = grid_parent_coordinates(centres, level)
    keys = cell_keys(parent, 2 ** (level - 1))
    if len(np.unique(keys)) != len(keys):
        raise ValueError(f"level {level}: duplicate grid-parent coordinates")
    return np.sort(keys), centres


def verify_nested_mesh(handle, level, child_parent_keys=None):
    """Match stored child octs and refined parent cells in both directions."""
    parent_level = level - 1
    group = handle[f"amr/level_{parent_level}"]
    centres = np.column_stack([group[f"xg_{axis}"][:] for axis in (1, 2, 3)])
    parent = grid_parent_coordinates(centres, parent_level)
    if child_parent_keys is None:
        if len(np.unique(cell_keys(parent, 2**(parent_level - 1)))) != len(parent):
            raise ValueError(f"level {parent_level}: duplicate AMR grid coordinates")
        child_parent_keys, _ = read_grid_keys(handle, level)
    nside = 2**parent_level
    son = np.asarray(group["son_flag"][:]).reshape(-1)
    if len(son) != 8 * len(parent) or not np.isin(son, (0, 1)).all():
        raise ValueError(f"level {parent_level}: malformed son_flag data")
    refined = np.flatnonzero(son)
    cells = 2 * parent[refined // 8] + CHILD_BITS[refined % 8]
    if not np.array_equal(np.sort(cell_keys(cells, nside)), child_parent_keys):
        raise ValueError(f"level {level}: child octs and refined parent cells disagree")
    return int(len(child_parent_keys))


def spatial_levels(xyz, grid_keys):
    levels = np.zeros(len(xyz), dtype=np.int8)
    for level, keys in grid_keys.items():
        nside = 2 ** (level - 1)
        parent_cell = np.floor(xyz * nside).astype(np.int64)
        query = cell_keys(parent_cell, nside)
        locations = np.searchsorted(keys, query)
        valid = locations < len(keys)
        inside = np.zeros(len(locations), dtype=bool)
        inside[valid] = keys[locations[valid]] == query[valid]
        levels[inside] = level
    return levels


def analyze(label, snapshot, snapshot_sha256, *, levels=LEVELS,
            expected_a=EXPECTED_A, mass_fine=MASS_FINE,
            expected_finest=6_272_696, expected_total=None, count_coarse=False,
            expected_mass_counts=None):
    if expected_mass_counts is not None and (not count_coarse or set(expected_mass_counts) != set(levels)):
        raise ValueError("Mass-family counts require all initial levels and an all-particle inventory")
    with h5py.File(snapshot, "r") as handle:
        aexp = float(np.asarray(handle["header"].attrs["aexp"]).item())
        if not np.isfinite(aexp) or abs(aexp - expected_a) > 1e-6:
            raise ValueError(f"{label}: expected a={expected_a}, found {aexp}")

        grid_keys = {}
        grid_counts = {}
        for level in levels:
            grid_keys[level], _ = read_grid_keys(handle, level)
            grid_counts[level] = int(len(grid_keys[level]))
        base_nside = 2 ** (levels[0] - 1)
        if grid_counts[levels[0]] != base_nside**3:
            raise ValueError(f"{label}: level-{levels[0]} grid blocks do not cover the full base mesh")
        nested_counts = {
            str(level): verify_nested_mesh(handle, level, grid_keys[level]) for level in levels[1:]
        }

        highest_son = np.asarray(handle[f"amr/level_{levels[-1]}/son_flag"][:]).reshape(-1)
        if len(highest_son) != 8 * grid_counts[levels[-1]] or np.any(highest_son != 0):
            raise ValueError(f"{label}: level {levels[-1]} is not the leaf-only maximum level")

        particles = handle["particles"]
        if not all(name in particles for name in ("mass", "levelp", "x_1", "x_2", "x_3")):
            raise ValueError(f"{label}: particle positions, masses, or levelp are missing")
        counts = np.zeros((len(levels), len(levels)), dtype=np.int64)
        coarse_counts = np.zeros(len(levels), dtype=np.int64)
        spatial_counts = np.zeros(len(levels), dtype=np.int64)
        integration_counts = np.zeros(len(levels), dtype=np.int64)
        finest_particles = 0
        total_particles = len(particles["mass"])
        if expected_mass_counts is not None:
            if ("ptypep" not in particles or particles["ptypep"].shape != (total_particles,)
                    or particles["ptypep"].dtype.kind not in "iu"):
                raise ValueError(f"{label}: expected the native CDM particle-type field")
            family_counts = np.zeros_like(counts)
        if expected_total is not None and total_particles != expected_total:
            raise ValueError(f"{label}: expected {expected_total} particles, found {total_particles}")
        for start in range(0, total_particles, 500_000):
            end = min(start + 500_000, total_particles)
            mass = np.asarray(particles["mass"][start:end])
            integration_level = np.asarray(particles["levelp"][start:end])
            fine = np.isclose(mass, mass_fine, rtol=1e-5, atol=0.0)
            if count_coarse and (not np.isfinite(mass).all() or np.any((~fine) & (mass <= mass_fine))):
                raise ValueError(f"{label}: invalid CDM mass family")
            if not count_coarse and not fine.any():
                continue

            xyz = np.column_stack(
                [particles[f"x_{axis}"][start:end] for axis in (1, 2, 3)]
            )
            if not count_coarse:
                xyz = xyz[fine]
            if not np.isfinite(xyz).all() or np.any((xyz < 0.0) | (xyz >= 1.0)):
                raise ValueError(f"{label}: invalid periodic particle coordinates")
            spatial_level = spatial_levels(xyz, grid_keys)
            if np.any(spatial_level < levels[0]):
                raise ValueError(f"{label}: particles fall outside the base mesh")
            if count_coarse:
                if expected_mass_counts is not None:
                    if np.any(particles["ptypep"][start:end] != 0):
                        raise ValueError(f"{label}: non-CDM particle in the CDM initialization control")
                    # Each initial oct partitions one parent mass among eight children.
                    for index, birth_level in enumerate(levels):
                        birth_mass = mass_fine * 8**(levels[-1] - birth_level)
                        selected = np.isclose(mass, birth_mass, rtol=1e-5, atol=0)
                        family_counts[index] += np.bincount(spatial_level[selected] - levels[0],
                                                           minlength=len(levels))
                coarse_counts += np.bincount(spatial_level[~fine] - levels[0], minlength=len(levels))
                spatial_level = spatial_level[fine]
            integration_level = integration_level[fine]
            if np.any((integration_level < levels[0]) | (integration_level > levels[-1])):
                raise ValueError(f"{label}: finest-mass integration levels outside the expected range")
            finest_particles += len(spatial_level)
            for idx, level in enumerate(levels):
                spatial_counts[idx] += np.count_nonzero(spatial_level == level)
                integration_counts[idx] += np.count_nonzero(integration_level == level)
            for integration in levels:
                selected = integration_level == integration
                if selected.any():
                    hist = np.bincount(
                        spatial_level[selected] - levels[0], minlength=len(levels)
                    )
                    counts[integration - levels[0], :] += hist

    if expected_finest is not None and finest_particles != expected_finest:
        raise ValueError(f"{label}: expected {expected_finest} finest-mass particles, found {finest_particles}")
    if not finest_particles:
        raise ValueError(f"{label}: no particles in the finest mass family")
    if int(counts.sum()) != finest_particles:
        raise ValueError(f"{label}: incomplete integration/spatial-level cross-tabulation")

    spatial_level_counts = {str(level): int(spatial_counts[i]) for i, level in enumerate(levels)}
    integration_level_counts = {
        str(level): int(integration_counts[i]) for i, level in enumerate(levels)
    }
    cross_tab = {
        str(integration): {
            str(spatial): int(counts[integration - levels[0], spatial - levels[0]])
            for spatial in levels
        }
        for integration in levels
    }
    result = {
        "label": label,
        "snapshot": str(snapshot),
        "snapshot_sha256": snapshot_sha256,
        "scale_factor": aexp,
        "finest_mass_particles": finest_particles,
        "level_grid_block_counts": {str(k): v for k, v in grid_counts.items()},
        "nested_child_grid_counts_by_level": nested_counts,
        "saved_integration_level_counts": integration_level_counts,
        "spatial_refinement_level_counts_from_grid_geometry": spatial_level_counts,
        "integration_level_by_spatial_level": cross_tab,
        f"fraction_of_finest_mass_particles_in_level{levels[-1]}_spatial_mesh": (
            spatial_counts[-1] / finest_particles
        ),
        "interpretation": (
            "Spatial level is the deepest AMR grid whose parent cell contains the particle. "
            "The saved levelp field is a particle integration/tree level and is cross-tabulated "
            "separately; it is not used to assign spatial resolution."
        ),
        "limits": (
            "This is a whole-domain mesh-resolution inventory. It does not identify final-halo "
            "membership, low-resolution contamination inside R200c, force error, or the final "
            "one-million-CDM-particle target. The adaptive and fixed-map runs have different "
            "mesh histories, so their counts are descriptive rather than a matched convergence test."
        ),
    }
    if count_coarse:
        if int(coarse_counts.sum()) + finest_particles != total_particles:
            raise ValueError(f"{label}: particle inventory is incomplete")
        result.update(
            total_cdm_particles=total_particles,
            coarser_mass_particles_by_spatial_level={
                str(level): int(coarse_counts[i]) for i, level in enumerate(levels)
            },
            limits=(
                "This is a whole-domain mesh inventory for a CDM-only particle population. "
                "It does not measure force convergence or low-resolution contamination inside the final halo."
            ),
        )
    if expected_mass_counts is not None:
        if family_counts.sum() != total_particles:
            raise ValueError(f"{label}: particle mass outside the initial CDM mass families")
        measured = dict(zip(levels, map(int, family_counts.sum(axis=1))))
        if measured != expected_mass_counts:
            raise ValueError(f"{label}: expected initial family counts {expected_mass_counts}, found {measured}")
        result["cdm_counts_by_birth_level_and_current_spatial_level"] = {
            str(level): dict(zip(map(str, levels), map(int, row))) for level, row in zip(levels, family_counts)
        }
        result["expected_initial_cdm_counts_by_birth_level"] = expected_mass_counts
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--adaptive", type=Path, required=True)
    parser.add_argument("--fixed-map", type=Path, required=True)
    parser.add_argument("--adaptive-sha256", required=True)
    parser.add_argument("--fixed-map-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {
        "status": "Z49_FINEST_MASS_SPATIAL_LEVEL_REVIEW_REQUIRED",
        "cases": [
            analyze("adaptive", args.adaptive, args.adaptive_sha256),
            analyze("fixed_map", args.fixed_map, args.fixed_map_sha256),
        ],
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
