"""Check gas remapping locally on the common coarsening of two AMR meshes."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates, verify_nested_mesh


def read_leaves(path):
    """Read one small, periodic, synchronized hydro snapshot in code units."""
    leaves = {}
    with h5py.File(path, "r") as handle:
        attrs = handle["header"].attrs
        epoch = {key: float(np.asarray(attrs[key]).item()) for key in ("time", "aexp", "boxlen")}
        first, last, boundaries = [int(np.asarray(attrs[key]).item()) for key in
                                   ("levelmin", "nlevelmax", "nboundary")]
        if not 1 <= first <= last <= 22 or boundaries != 0 or epoch["boxlen"] != 1.:
            raise ValueError("Expected a periodic AMR snapshot with unit code box")
        if not np.isfinite(list(epoch.values())).all() or epoch["aexp"] <= 0:
            raise ValueError("Invalid snapshot epoch")
        fields = None
        count = 0
        nside = 2**(first - 1)
        for level in range(first, last + 1):
            if f"amr/level_{level}" not in handle:
                # Verify that the last stored level does not point to missing children.
                break
            amr = handle[f"amr/level_{level}"]
            hydro = handle[f"hydro/level_{level}"]
            centres = np.column_stack([amr[f"xg_{axis}"][:] for axis in (1, 2, 3)])
            parents = grid_parent_coordinates(centres, level)
            if level == first:
                if len(parents) != nside**3 or len(np.unique(parents, axis=0)) != nside**3:
                    raise ValueError("Incomplete or duplicate base-grid coverage")
            else:
                verify_nested_mesh(handle, level)
            flags = amr["son_flag"][:]
            if flags.shape != (8 * len(parents),) or not np.isin(flags, (0, 1)).all():
                raise ValueError(f"Level {level} has malformed child flags")
            names = sorted((key for key in hydro if key.startswith("uold_")), key=lambda key: int(key[5:]))
            if fields is None:
                fields = names
            if names != fields or len(fields) < 5:
                raise ValueError("Hydro variable inventory changes by level")
            leaf = flags == 0
            if any(hydro[name].shape != flags.shape for name in fields):
                raise ValueError(f"Level {level} has malformed hydro arrays")
            state = np.column_stack([hydro[name][:][leaf] for name in fields])
            if not np.isfinite(state).all() or np.any(state[:, 0] <= 0):
                raise ValueError(f"Level {level} has invalid leaf hydro state")
            coordinates = (2 * parents[:, None, :] + CHILD_BITS).reshape(-1, 3)[leaf]
            for coordinate, values in zip(coordinates, state):
                leaves[(level, *map(int, coordinate))] = values * 2.**(-3 * level)
            count += len(state)
        if not leaves or count != len(leaves) or np.any(flags):
            raise ValueError("Empty, duplicated, or incomplete leaf hierarchy")
    return epoch, fields, leaves


def parent(cell):
    level, x, y, z = cell
    return level - 1, x // 2, y // 2, z // 2


def integrate_on_common_cells(leaves, other):
    result = {}
    for cell, integral in leaves.items():
        region = cell
        while region not in other and region[0] > 0:
            region = parent(region)
        # If the other mesh is finer here, retain this mesh's leaf.
        key = region if region in other else cell
        if key not in result:
            result[key] = integral.copy()
        else:
            result[key] += integral
    return result


def compare(before, after):
    """Compare each integrated conserved field before and after pure repartition."""
    if before.resolve() == after.resolve():
        raise ValueError("Expected separate before and after snapshots")
    epoch, fields, old = read_leaves(before)
    new_epoch, new_fields, new = read_leaves(after)
    if epoch != new_epoch or fields != new_fields:
        raise ValueError("Expected the same physical epoch, code box, and hydro variables")
    old_regions = integrate_on_common_cells(old, new)
    new_regions = integrate_on_common_cells(new, old)
    if old_regions.keys() != new_regions.keys():
        raise ValueError("The two snapshots do not have a common domain partition")

    first = np.stack(list(old_regions.values()))
    second = np.stack([new_regions[key] for key in old_regions])
    change = second - first
    return dict(
        before=str(before.resolve()), after=str(after.resolve()), epoch=epoch,
        leaves_before=len(old), leaves_after=len(new), unchanged_leaf_keys=len(old.keys() & new.keys()),
        common_regions=len(old_regions),
        fields={
            field: dict(
                total_before_code=float(first[:, i].sum()),
                total_after_code=float(second[:, i].sum()),
                total_change_code=float(change[:, i].sum()),
                maximum_local_absolute_change_code=float(abs(change[:, i]).max()),
                sum_local_absolute_changes_code=float(abs(change[:, i]).sum()),
            )
            for i, field in enumerate(fields)
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = compare(args.before, args.after)
    with args.output.open("x") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
