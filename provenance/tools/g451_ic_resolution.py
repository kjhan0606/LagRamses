"""Compare fixed-epoch G451 snapshots from the L12 view and the L13 hierarchy."""

from concurrent.futures import ProcessPoolExecutor
import filecmp
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

from g451_radial_flow import RADII, quadrature
from g451_region_history import measure, separation_kpc
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import leaf_forces


EPOCH = 0.011699877790578905


def registration(path):
    table = np.genfromtxt(path, names=True, delimiter=",")
    ids = table["parent_id"].astype(np.int64)
    xyz = np.column_stack([table[k] for k in ("ix", "iy", "iz")]).astype(int)
    masks = {name: table[name] == 1 for name in ("intersection", "union")}
    masks["full"] = np.ones(len(ids), dtype=bool)
    if (not np.all(np.diff(ids) > 0) or not np.all((0 <= xyz) & (xyz < 256))
            or len(np.unique(xyz, axis=0)) != 2015 or len(ids) != 2015
            or masks["intersection"].sum() != 175 or masks["union"].sum() != 223
            or np.any(masks["intersection"] & ~masks["union"])):
        raise ValueError("Invalid G451 parent-cell selection")
    lookup = np.full((256,) * 3, -1, dtype=np.int32)
    lookup[tuple(xyz.T)] = np.arange(len(ids))
    return ids, masks, lookup


def verify_snapshot(run, marker):
    if (run / "FAILED").exists() or (run / "COMPLETE").read_text().strip() != marker:
        raise ValueError(f"Unverified snapshot in {run}")
    manifests = ("artifacts.sha256", "checkpoint.sha256")
    subprocess.run(["sha256sum", "--strict", "--status", "-c", *manifests], cwd=run, check=True)
    checkpoint = run / "output_00001/data_00001.h5"
    if checkpoint.is_symlink() or not checkpoint.is_file():
        raise ValueError(f"Expected a native checkpoint in {run}")
    return checkpoint, {name: hashlib.sha256((run / name).read_bytes()).hexdigest()
                        for name in manifests}


def common_initial_fields(coarse, fine, staged):
    for level in range(8, 12):
        if not (coarse / f"ic{level}").samefile(fine / f"ic{level}"):
            raise ValueError(f"Initial L{level} views differ")
    low, high = coarse / "ic12", fine / "ic12"
    fields = sorted(p.name for p in high.glob("ic_*"))
    if fields != sorted(p.name for p in low.glob("ic_*")) or "ic_refmap" not in fields:
        raise ValueError("Incomplete L12 fields")
    for field in fields:
        shared = (low / field).samefile(high / field)
        if shared != (field != "ic_refmap"):
            raise ValueError(f"Unexpected sharing of L12 {field}")
    if (coarse / "ic13").exists() or not (fine / "ic13").samefile(staged / "ic13"):
        raise ValueError("Unexpected L13 initial level")
    if not filecmp.cmp(coarse / "ramses_final3d", fine / "ramses_final3d", shallow=False):
        raise ValueError("The two resolutions use different executables")
    return [field for field in fields if field != "ic_refmap"]


def field_on_spheres(path, centre, directions, box):
    offsets = RADII[:, None, None] * directions[None, :, :] / box
    points = np.minimum((centre + offsets.reshape(-1, 3)) % 1., np.nextafter(1., 0.))
    with h5py.File(path) as snap:
        hdr = snap["header"].attrs
        units = physical_units(path, *(hdr[name].item() for name in
                               ("aexp", "boxlen_ini", "h0", "omega_m")))
        np.testing.assert_allclose(units.box_kpc, box, rtol=1e-11, atol=0)
        levels, rows, forces = leaf_forces(
            snap, np.vstack((centre, points)), hdr["levelmin"].item(), hdr["nlevelmax"].item())
    factor = units.box_kpc * M_PER_KPC / units.time_seconds**2
    shape = len(RADII), len(directions)
    relative_force = (forces[1:] - forces[0]).reshape(*shape, 3) * factor
    addresses = np.column_stack((levels[1:], rows[1:])).reshape(*shape, 2)
    centre_leaf = (levels[0], rows[0])
    return relative_force, addresses, centre_leaf, forces[0] * factor


def force_comparison(coarse, fine, directions, weights, box):
    results = []
    for i, radius in enumerate(RADII):
        arrays = [branch[0][i] for branch in (coarse, fine)]
        inward = [-float(weights @ np.sum(g * directions, axis=1)) for g in arrays]
        delta = arrays[0] - arrays[1]
        rms = float(np.sqrt(weights @ np.sum(delta**2, axis=1)))
        norm = float(np.sqrt(weights @ np.sum(arrays[1]**2, axis=1)))
        support = {}
        for name, (_, leaves, centre_leaf, _) in zip(("l12", "l13"), (coarse, fine), strict=True):
            cells = leaves[i]
            max_width = float(box / np.exp2(cells[:, 0].min()))
            overlap = int(np.sum(np.all(cells == centre_leaf, axis=1)))
            support[name] = dict(max_leaf_width_kpc=max_width, centre_leaf_samples=overlap,
                                 distinct_leaves=len(np.unique(cells, axis=0)),
                                 resolved=bool(radius >= 2 * max_width and overlap == 0))
        results.append(dict(radius_kpc=float(radius), sample_support=support,
                            resolved_in_both=all(s["resolved"] for s in support.values()),
                            inward_l12_m_s2=inward[0], inward_l13_m_s2=inward[1],
                            vector_difference_rms_m_s2=rms, l13_vector_rms_m_s2=norm,
                            vector_difference_over_l13_rms=rms / norm if norm else None))
    return results


def region_differences(mass, tag, masks):
    result = {}
    for name, mask in masks.items():
        low, high = mass[:, mask]
        tracer_totals = tag[:, mask].sum(axis=1)
        result[name] = dict(parent_cells=int(mask.sum()), l12_density_over_box_mean=float(low.mean()),
                            l13_density_over_box_mean=float(high.mean()),
                            l12_minus_l13_mass_fraction=float(low.sum() / high.sum() - 1),
                            density_difference_rms_over_box_mean=float(np.sqrt(np.mean((low - high)**2))),
                            l12_tracer_weighted_mass=float(tracer_totals[0]),
                            l13_tracer_weighted_mass=float(tracer_totals[1]))
    return result


def compare_model(model, coarse, fine, staged):
    replay = staged is None
    if replay:
        checkpoints = [verify_snapshot(coarse, f"G451_EPOCH_VERIFIED {model}")] * 2
    else:
        checkpoints = [verify_snapshot(coarse, f"G451_L12_EPOCH_VERIFIED {model}"),
                       verify_snapshot(fine, f"G451_L13_EPOCH_VERIFIED {model}")]
    paths = [path for path, _ in checkpoints]
    shared = [] if replay else common_initial_fields(coarse, fine, staged)
    ids, masks, lookup = registration("parent_cells.csv.gz")
    measured = [measure(path, model, ids, masks, lookup) for path in paths]
    mass, tag, state = zip(*measured, strict=True)
    low, high = state
    np.testing.assert_allclose([low["aexp"], high["aexp"]], EPOCH, rtol=1e-11, atol=0)
    box = high["box_kpc"]
    np.testing.assert_allclose(low["box_kpc"], box, rtol=1e-11, atol=0)
    # Anchor both fields at the fine mesh's maximum hydrogen density inside
    # the 175-cell progenitor intersection. Padded zoom cells cannot set it.
    centre = np.asarray(high["peaks"]["intersection"]["xyz_box"])
    directions, weights = quadrature(24)
    fields = [field_on_spheres(p, centre, directions, box) for p in paths]
    shells = force_comparison(*fields, directions, weights, box)
    if replay:
        np.testing.assert_array_equal(*mass)
        np.testing.assert_array_equal(*tag)
        np.testing.assert_array_equal(fields[0][0], fields[1][0])
        np.testing.assert_array_equal(fields[0][1], fields[1][1])
    return dict(snapshots=[str(p) for p in paths], manifest_digests=[sha for _, sha in checkpoints],
                shared_l12_fields=shared, l12=low, l13=high, anchor_box=centre.tolist(),
                intersection_peak_separation_kpc=float(separation_kpc(
                    low["peaks"]["intersection"]["xyz_box"], centre, box)),
                centre_accelerations_m_s2=[branch[3].tolist() for branch in fields],
                region_differences=region_differences(np.array(mass), np.array(tag), masks),
                sphere_samples=len(directions), shells=shells)


def main(mode, stage, *runs):
    if len(runs) != 4 or mode not in ("compare", "replay"):
        raise ValueError("Expected two checkpoint paths per model")
    same_paths = [a == b for a, b in zip(runs[::2], runs[1::2], strict=True)]
    if same_paths != [mode == "replay"] * 2:
        raise ValueError("Each replay repeats a snapshot. Each science pair has distinct inputs.")
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = {
            model: pool.submit(compare_model, model, Path(low), Path(high),
                               Path(stage) / model if mode == "compare" else None)
            for model, low, high in zip("lq", runs[::2], runs[1::2], strict=True)
        }
        models = {model: job.result() for model, job in tasks.items()}
    with open("comparison.json", "x") as handle:
        json.dump(dict(mode=mode, aexp=EPOCH, redshift=1 / EPOCH - 1, models=models),
                  handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
