"""Bound the origin of QUMOND zoom gas from its conserved AMR level tag."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from g434_matched_thermal import CHUNK, LEVEL, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

REGIONS = ("outside_initial_mask", "inside_initial_mask")
COLUMNS = ("gas_mass", "level_tag_moment", "invalid_tag_gas_mass",
           "refined_origin_min", "refined_origin_max", "level12_origin_min", "level12_origin_max")


def origin_bounds(tag):
    # An initial parcel has an integer tag between 8 and 12. A mixed cell
    # stores only the mean, so origin fractions generally have intervals.
    valid = (tag >= 8.-1.e-10) & (tag <= 12.+1.e-10)
    excess = np.clip(tag, 8., 12.)-8.
    return valid, (
        np.where(valid, excess/4., 0.), np.where(valid, np.minimum(excess, 1.), 1.),
        np.where(valid, np.maximum(excess-3., 0.), 0.), np.where(valid, excess/4., 1.),
    )


def measure(path, mask):
    levels = {}
    with h5py.File(path, "r") as snapshot:
        header = snapshot["header"].attrs
        lo, hi, source = (int(header[key].item()) for key in ("levelmin", "nlevelmax", "qumond_source_mode"))
        if lo != LEVEL or not source & 16 or not bool(header["qumond_force_enabled"].item()):
            raise ValueError("Expected the native QUMOND refinement level tracer")
        epoch = float(header["aexp"].item())
        step = int(header["nstep_coarse"].item())
        volume = np.zeros(2, dtype=np.int64)
        for level in range(lo, hi+1):
            name = f"level_{level}"
            if name not in snapshot["amr"]:
                continue
            amr = snapshot["amr"][name]
            hydro = snapshot["hydro"][name]
            sums = np.zeros((2, len(COLUMNS)))
            for start in range(0, len(amr["xg_1"]), CHUNK):
                stop = min(start+CHUNK, len(amr["xg_1"]))
                slab = slice(8*start, 8*stop)
                flag = amr["son_flag"][slab].reshape(-1, 8)
                if not np.isin(flag, (0, 1)).all():
                    raise ValueError("Invalid child flags")
                parents, child = np.nonzero(flag == 0)
                centers = np.column_stack([amr[f"xg_{i}"][start:stop] for i in (1, 2, 3)])
                cells = 2*grid_parent_coordinates(centers, level)[parents] + CHILD_BITS[child]
                region = mask[tuple((cells >> (level-lo)).T)]
                volume += np.bincount(region, minlength=2)*8**(hi-level)
                rho, tracer = (hydro[f"uold_{index}"][slab].reshape(-1, 8)[parents, child]
                               for index in (1, 18))
                if not np.isfinite([rho, tracer]).all() or np.any(rho <= 0.):
                    raise ValueError("Invalid leaf gas or conserved tag")
                tag = 128.*tracer/rho
                valid, bounds = origin_bounds(tag)
                channels = (np.ones_like(rho), tag, ~valid, *bounds)
                mass = rho*8.**(-level)
                for j, channel in enumerate(channels):
                    sums[:,j] += np.bincount(region, weights=mass*channel, minlength=2)
            levels[level] = sums
    np.testing.assert_array_equal(volume, np.bincount(mask.ravel(), minlength=2)*8**(hi-lo))
    sums = sum(levels.values())

    def fraction(key, selected, other):
        low, high = (COLUMNS.index(f"{key}_{suffix}") for suffix in ("min", "max"))
        denominator_min, denominator_max = selected[low]+other[high], selected[high]+other[low]
        return [float(selected[low]/denominator_min) if denominator_min else None,
                float(selected[high]/denominator_max) if denominator_max else None]

    fine = sum((value.sum(axis=0) for level, value in levels.items() if level >= 12), np.zeros(len(COLUMNS)))
    coarser = sum((value.sum(axis=0) for level, value in levels.items() if level < 12), np.zeros(len(COLUMNS)))
    return dict(
        scale_factor=epoch, coarse_step=step,
        by_level={level: {name: dict(zip(COLUMNS, row.tolist(), strict=True))
                          for name, row in zip(REGIONS, value, strict=True)} for level, value in levels.items()},
        global_level_tag_moment=float(sums[:,1].sum()), total_gas_mass=float(sums[:,0].sum()),
        invalid_tag_gas_fraction=float(sums[:,2].sum()/sums[:,0].sum()),
        fraction_outside_initial_mask={key: fraction(key, sums[0], sums[1])
                                       for key in ("refined_origin", "level12_origin")},
        fraction_at_current_level12_or_finer={key: fraction(key, fine, coarser)
                                              for key in ("refined_origin", "level12_origin")},
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mask", type=Path)
    p.add_argument("snapshots", type=Path, nargs="+")
    args = p.parse_args()
    mask, _ = refmap(args.mask)
    rows = [measure(path, mask) for path in args.snapshots]
    if any(a["coarse_step"] >= b["coarse_step"] for a,b in zip(rows, rows[1:])):
        raise ValueError("Expected chronological checkpoints")
    print(json.dumps(rows, indent=2, allow_nan=False))
