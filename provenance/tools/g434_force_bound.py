"""Bound the Group 434 force difference with the reverse triangle inequality."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from g434_matched_thermal import CHUNK, LEVEL, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

REGIONS = ("unmarked", "initial_zoom_mask")


def reference(snapshot, marker, qumond):
    """Integrate the force norm over native leaf volumes in the two fixed regions."""
    force_squared = np.zeros(2)
    leaves = np.zeros(2, dtype=np.int64)
    volume = np.zeros(2, dtype=np.int64)
    with h5py.File(snapshot, "r") as h:
        attrs = h["header"].attrs
        lo, hi, boundary = (attrs[name].item() for name in ("levelmin", "nlevelmax", "nboundary"))
        scale_factor = attrs["aexp"].item()
        step = attrs["nstep_coarse"].item()
        if lo != LEVEL or not LEVEL <= hi <= 13 or boundary or attrs["boxlen"].item() != 1 or step != 24:
            raise ValueError("Unexpected Group 434 QUMOND checkpoint geometry or epoch")
        np.testing.assert_allclose(scale_factor, qumond["final_scale_factor"], atol=0, rtol=1e-11)
        for name in h["amr"]:
            level = int(name.removeprefix("level_"))
            if not lo <= level <= hi:
                raise ValueError(f"Unexpected AMR level {name}")
            amr, gravity = h["amr"][name], h["gravity"][name]
            grids = len(amr["xg_1"])
            for start in range(0, grids, CHUNK):
                stop = min(start + CHUNK, grids)
                slab = slice(8 * start, 8 * stop)
                sons = amr["son_flag"][slab].reshape(-1, 8)
                if not np.isin(sons, (0, 1)).all():
                    raise ValueError("Invalid AMR child flags")
                parents, children = np.nonzero(sons == 0)
                centers = np.column_stack([amr[f"xg_{i}"][start:stop] for i in (1, 2, 3)])
                coords = (2 * grid_parent_coordinates(centers, level)[parents] + CHILD_BITS[children]) >> (level - LEVEL)
                region = marker[tuple(coords.T)]
                count = np.bincount(region, minlength=2)
                leaves += count
                volume += count * 8 ** (hi - level)
                force = np.array([gravity[f"f_{i}"][slab].reshape(-1, 8)[parents, children] for i in (1, 2, 3)])
                force_squared += np.bincount(region, weights=np.sum(force**2, axis=0), minlength=2) * 8.0**(-level)
    np.testing.assert_array_equal(volume, np.bincount(marker.ravel(), minlength=2) * 8 ** (hi - LEVEL))
    np.testing.assert_equal(leaves.sum(), qumond["final_leaves"])
    total = float(np.sqrt(force_squared.sum()))
    np.testing.assert_allclose(total, qumond["rms_force"][-1], atol=0, rtol=1e-8)
    return dict(
        scale_factor=scale_factor,
        coarse_step=step,
        total_force_l2=total,
        regions={
            name: dict(leaves=int(leaves[i]), code_volume=float(volume[i] * 8.0**(-hi)),
                       force_l2=float(np.sqrt(force_squared[i])))
            for i, name in enumerate(REGIONS)
        },
    )


def bound(qumond, newton, timestep):
    """Use the full-box Newtonian force norm as an upper bound in each region."""
    np.testing.assert_allclose(
        [newton["final_scale_factor"], timestep["scale_factor"]], qumond["scale_factor"], atol=0, rtol=1e-11
    )
    np.testing.assert_equal(
        [newton["final_coarse_step"], timestep["reference_step"]], [qumond["coarse_step"]] * 2
    )
    np.testing.assert_equal(newton["final_leaves"], sum(row["leaves"] for row in qumond["regions"].values()))
    upper_newton = newton["rms_force"][-1]
    if not np.isfinite(upper_newton) or upper_newton <= 0:
        raise ValueError("Invalid Newtonian force norm")
    regions = {}
    for name, row in qumond["regions"].items():
        candidate = timestep["regions"][name]
        if candidate["leaves"] != row["leaves"]:
            raise ValueError("Timestep comparison used different regional leaf counts")
        error = candidate["fields"]["force"]["relative_rms_error"] * row["force_l2"]
        if not np.isfinite(error) or error < 0:
            raise ValueError("Invalid QUMOND timestep difference")
        # In a fixed region the RMS normalization cancels from the ratio.
        lower_signal = max(0.0, row["force_l2"] - upper_newton)
        upper_ratio = error / lower_signal if lower_signal else None
        regions[name] = dict(
            force_difference_lower_l2=lower_signal,
            timestep_difference_l2=error,
            timestep_to_signal_upper=upper_ratio,
            proves_below_ten_percent=upper_ratio is not None and upper_ratio < 0.1,
        )
    return dict(scale_factor=qumond["scale_factor"], newton_total_force_l2=upper_newton, regions=regions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    scan = modes.add_parser("reference")
    verdict = modes.add_parser("bound")
    for command, names in ((scan, ("snapshot", "mask", "qumond")), (verdict, ("qumond", "newton", "timestep"))):
        for name in (*names, "output"):
            command.add_argument(name, type=Path)
    args = parser.parse_args()
    qumond = json.loads(args.qumond.read_text())
    if args.mode == "reference":
        marker, _ = refmap(args.mask)
        result = reference(args.snapshot, marker, qumond)
    else:
        result = bound(qumond, json.loads(args.newton.read_text()), json.loads(args.timestep.read_text()))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
