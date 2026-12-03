"""Compare gravity sampled by two fixed-source zoom force runs at identical rings."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def ring_index(report):
    rings = report["rings"]
    by_location = {(row["height_physical_kpc"], row["radius_physical_kpc"]): row for row in rings}
    if not by_location or len(by_location) != len(rings):
        raise ValueError("Expected a nonempty set of unique ring locations")
    return by_location


def measure_change(coarser, finer):
    """Report per-ring changes while keeping sampling and force information distinct."""
    if coarser["snapshot"] == finer["snapshot"]:
        raise ValueError("The resolution comparison requires two distinct snapshots")
    if coarser["azimuths_per_ring"] != finer["azimuths_per_ring"]:
        raise ValueError("Ring azimuth counts differ")
    for key in ("scale_factor", "center_box", "disc_normal", "physical_box_kpc", "time_unit_seconds"):
        old = np.asarray(coarser[key], dtype=float)
        new = np.asarray(finer[key], dtype=float)
        if old.shape != new.shape or not np.allclose(old, new, rtol=1e-12, atol=1e-14):
            raise ValueError(f"Ring sampling differs in {key}")

    coarse_rings, fine_rings = map(ring_index, (coarser, finer))
    if coarse_rings.keys() != fine_rings.keys():
        raise ValueError("Ring radii or heights differ")
    comparison = []
    for (height, radius), fine in fine_rings.items():
        coarse = coarse_rings[height, radius]
        coarse_width, fine_width = [row["cell_width_physical_min_median_max_kpc"][-1] for row in (coarse, fine)]
        coarse_force, fine_force = [row["inward_force_median_m_s2"] for row in (coarse, fine)]
        coarse_speed, fine_speed = [row["force_equivalent_speed_km_s"] for row in (coarse, fine)]
        delta_force = fine_force - coarse_force
        paired_speed = coarse_speed is not None and fine_speed is not None
        comparison.append({
            "radius_physical_kpc": radius,
            "height_physical_kpc": height,
            "maximum_leaf_width_kpc_coarser_finer": [coarse_width, fine_width],
            "maximum_leaf_width_ratio_finer_to_coarser": fine_width / coarse_width,
            "distinct_leaf_cells_coarser_finer": [row["distinct_leaf_cells"] for row in (coarse, fine)],
            "azimuths_in_center_leaf_coarser_finer": [row["azimuths_in_center_leaf"] for row in (coarse, fine)],
            "inward_force_median_m_s2_coarser_finer": [coarse_force, fine_force],
            "inward_force_change_m_s2": delta_force,
            "absolute_force_change_over_fine_force_magnitude": (
                abs(delta_force / fine_force) if fine_force != 0 else None
            ),
            "force_equivalent_speed_km_s_coarser_finer": [coarse_speed, fine_speed],
            "force_equivalent_speed_change_km_s": fine_speed - coarse_speed if paired_speed else None,
        })
    return {
        "snapshot_coarser": coarser["snapshot"],
        "snapshot_finer": finer["snapshot"],
        "scale_factor": finer["scale_factor"],
        "center_box": finer["center_box"],
        "disc_normal": finer["disc_normal"],
        "physical_box_kpc": finer["physical_box_kpc"],
        "azimuths_per_ring": finer["azimuths_per_ring"],
        "rings": comparison,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarser", type=Path, help="Ring JSON from the coarser lagRamses force calculation")
    parser.add_argument("finer", type=Path, help="Ring JSON from the finer calculation with the same physical inputs")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    paths = (args.coarser, args.finer)
    payloads = [path.read_bytes() for path in paths]
    result = measure_change(*(json.loads(payload) for payload in payloads))
    result["input_reports"] = {
        label: {"path": str(path.resolve()), "sha256": hashlib.sha256(payload).hexdigest()}
        for label, path, payload in zip(("coarser", "finer"), paths, payloads)
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
