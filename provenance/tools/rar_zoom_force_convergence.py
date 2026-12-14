"""Compare gravity sampled by two fixed-source zoom force runs at identical rings."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights


def ring_index(report):
    rings = report["rings"]
    by_location = {(row["height_physical_kpc"], row["radius_physical_kpc"]): row for row in rings}
    if not by_location or len(by_location) != len(rings):
        raise ValueError("Expected a nonempty set of unique ring locations")
    return by_location


def curvature(rings):
    """Use matched physical triplets at each height, including unsupported windows."""
    for height in sorted({r["height_physical_kpc"] for r in rings}):
        rows = sorted((r for r in rings if r["height_physical_kpc"] == height),
                      key=lambda r: r["radius_physical_kpc"])
        radii = np.array([r["radius_physical_kpc"] for r in rows])
        forces = np.array([r["inward_force_median_m_s2_coarser_finer"] for r in rows])
        if not np.isfinite(forces).all() or not np.all(np.isfinite(radii) & (radii > 0)):
            raise ValueError("Invalid acceleration or radius")
        for stride in STRIDES:
            indices, weights = contrast_weights(np.log10(radii), stride)
            for idx, w in zip(indices, weights, strict=True):
                window = [rows[i] for i in idx]
                row = dict(height_kpc=height, radii_kpc=radii[idx].tolist(), stride=stride,
                           all_max_widths_decreased=all(
                               r["maximum_leaf_width_ratio_finer_to_coarser"] < 1 for r in window),
                           touches_center_leaf=any(any(r["azimuths_in_center_leaf_coarser_finer"])
                                                   for r in window))
                if np.any(forces[idx] <= 0):
                    yield dict(row, status="nonpositive_inward_force")
                    continue
                # Subtract a common offset in each column before applying the weights.
                logs = np.log10(forces[idx])
                coarse, fine = w @ (logs - logs[1])
                yield dict(row, status="measured", coarse_dex=float(coarse), fine_dex=float(fine),
                           change_dex=float(fine-coarse),
                           absolute_weighted_shift_dex=float(abs(w) @ abs(logs[:,1]-logs[:,0])))


def model_gap(primary, control):
    """Compare model contrasts without assuming correlated resolution shifts."""
    for key in ("scale_factor", "azimuths_per_ring"):
        if primary[key] != control[key]:
            raise ValueError("Model sampling differs in " + key)
    if ring_index(primary).keys() != ring_index(control).keys():
        raise ValueError("Model ring locations differ")
    for a, b in zip(primary["curvature"], control["curvature"], strict=True):
        row = {k:a[k] for k in ("height_kpc", "radii_kpc", "stride")}
        if any(b[k] != v for k,v in row.items()):
            raise ValueError("Model triplets differ")
        row["radial_support"] = {"primary": a.get("radial_support"), "control": b.get("radial_support")}
        if a["status"] != "measured" or b["status"] != "measured":
            yield dict(row, status="unsupported")
            continue
        gaps = {x+"_"+y+"_dex":a[x+"_dex"]-b[y+"_dex"]
                for x in ("coarse","fine") for y in ("coarse","fine")}
        lo, hi = min(gaps.values()), max(gaps.values())
        # Each log-radius interpolation contrast has L1 weight two.
        # Equal independent absolute log-force bounds at six points add to 4 epsilon.
        budget = abs(gaps["fine_fine_dex"]) / 4
        yield dict(row, status="measured", primary_minus_control=gaps,
                   equal_log_force_error_limit_dex=budget,
                   symmetric_fractional_force_error_limit=float(-np.expm1(-np.log(10.)*budget)),
                   minimum_dex=lo, maximum_dex=hi, same_nonzero_sign=lo>1e-13 or hi< -1e-13,
                   both_refined_without_center_overlap=all(
                       r["all_max_widths_decreased"] and not r["touches_center_leaf"] for r in (a,b)))


def attach_support(bends, report, scale):
    """Legacy reports lack leaf identities. Leave their overlap unknown."""
    def key(row):
        return row["height_kpc"], tuple(row["radii_kpc"])
    index = {}
    if "radial_support" in report:
        data = report["radial_support"]
        index = {key(row): row for row in data}
        if len(index) != len(data) or set(index) != {key(row) for row in bends}:
            raise ValueError("Radial support does not match the measured windows")
    for row in bends:
        row.setdefault("radial_support", {})[scale] = index.get(key(row))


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
    bends = list(curvature(comparison))
    attach_support(bends, coarser, "coarse")
    attach_support(bends, finer, "fine")
    return {
        "snapshot_coarser": coarser["snapshot"],
        "snapshot_finer": finer["snapshot"],
        "scale_factor": finer["scale_factor"],
        "center_box": finer["center_box"],
        "disc_normal": finer["disc_normal"],
        "physical_box_kpc": finer["physical_box_kpc"],
        "azimuths_per_ring": finer["azimuths_per_ring"],
        "rings": comparison,
        "curvature": bends,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarser", type=Path, help="Ring JSON from the coarser lagRamses force calculation")
    parser.add_argument("finer", type=Path, help="Ring JSON from the finer calculation with the same physical inputs")
    parser.add_argument("output", type=Path)
    parser.add_argument("--control", type=Path, nargs=2, metavar=("COARSE", "FINE"),
                        help="Matched physical rings for a second gravity model")
    args = parser.parse_args()
    paths = (args.coarser, args.finer, *(args.control or []))
    payloads = [path.read_bytes() for path in paths]
    reports = [json.loads(payload) for payload in payloads]
    result = measure_change(*reports[:2])
    if args.control:
        if len({r["snapshot"] for r in reports}) != 4:
            raise ValueError("Expected four distinct source snapshots")
        result["control"] = measure_change(*reports[2:])
        result["curvature_gap"] = list(model_gap(result, result["control"]))
    result["input_reports"] = {
        label: {"path": str(path.resolve()), "sha256": hashlib.sha256(payload).hexdigest()}
        for label, path, payload in zip(("coarser", "finer", "control_coarser", "control_finer"), paths, payloads)
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
