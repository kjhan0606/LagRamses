"""Measure how well a single density cut per level preserves a zoom map."""

import argparse
import csv

import h5py
import numpy as np


def audit_level(checkpoint, level):
    group = checkpoint[f"amr/level_{level}"]
    son_flag = group["son_flag"][:]
    density = checkpoint[f"hydro/level_{level}/uold_1"][:]
    cell_count = 8 * int(group.attrs["ngrid_total"])
    if son_flag.shape != (cell_count,) or density.shape != son_flag.shape:
        raise ValueError(f"level {level} checkpoint has incompatible cell arrays")
    if np.any((son_flag != 0) & (son_flag != 1)):
        raise ValueError(f"level {level} checkpoint has invalid refinement flags")
    if np.any(~np.isfinite(density)) or np.any(density <= 0):
        raise ValueError(f"level {level} checkpoint has invalid gas densities")
    mask = son_flag == 1
    count = np.count_nonzero(mask)
    if count != int(checkpoint[f"amr/level_{level + 1}"].attrs["ngrid_total"]):
        raise ValueError(f"level {level} child flag count disagrees with the next level")

    refined = density[mask]
    unrefined = density[~mask]
    min_refined = refined.min()
    max_unrefined = unrefined.max()
    # The cut uses >=, so count all ties at each reported threshold.
    budget_cut = np.partition(density, cell_count - count)[cell_count - count]
    return {
        "level": level,
        "cells": cell_count,
        "refined_cells": count,
        "min_refined_density": min_refined,
        "max_unrefined_density": max_unrefined,
        "new_cells_if_all_retained": np.count_nonzero(unrefined >= min_refined),
        "lost_cells_if_no_new": np.count_nonzero(refined <= max_unrefined),
        "budget_cut_density": budget_cut,
        "new_cells_at_budget_cut": np.count_nonzero(unrefined >= budget_cut),
        "lost_cells_at_budget_cut": np.count_nonzero(refined < budget_cut),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint")
    parser.add_argument("output")
    parser.add_argument("--levelmin", required=True, type=int)
    args = parser.parse_args()
    with h5py.File(args.checkpoint, "r") as checkpoint:
        levels = sorted(int(key.removeprefix("level_")) for key in checkpoint["amr"]
                        if key.startswith("level_"))
        levels = [level for level in levels if level >= args.levelmin]
        if len(levels) < 2 or levels != list(range(args.levelmin, levels[-1] + 1)):
            raise ValueError("checkpoint must contain consecutive AMR levels")
        rows = [audit_level(checkpoint, level) for level in levels[:-1]]
    with open(args.output, "x", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
