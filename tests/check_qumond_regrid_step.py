"""Audit actual AMR changes in the bounded QUMOND gas regression."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from rar_amr_remap_inventory import compare, integrate_on_common_cells, parent, read_leaf_table


def records(lines, tag, count):
    found = []
    for line in lines:
        if line.split(maxsplit=1)[0] != tag:
            continue
        fields = line.split()[1:]
        while len(fields) < count:
            fields.extend(next(lines).split())
        if len(fields) != count:
            raise ValueError(f"Malformed {tag} record")
        values = [float(item.replace("D", "E")) for item in fields]
        if not np.isfinite(values).all():
            raise ValueError(f"Nonfinite {tag} record")
        found.append(values)
    return np.array(found)


def read_field(path, expected):
    with path.open() as stream:
        constants = stream.readline().split()
        epoch = stream.readline().split()
        if constants[:2] != ["#", "constants"] or epoch[:2] != ["#", "epoch"]:
            raise ValueError(f"Missing field metadata in {path}")
        np.testing.assert_allclose([float(value) for value in epoch[2:]], expected[:2], rtol=0., atol=1e-14)
        data = np.loadtxt(stream, ndmin=2)
    if data.shape != (int(expected[2]), 13) or not np.isfinite(data).all() or np.any(data[:, 6] <= 0.):
        raise ValueError(f"Malformed or nonphysical leaf state in {path}")
    np.testing.assert_allclose(np.sum(data[:, 5]**3), 1., rtol=0., atol=1e-14)
    rms = np.sqrt(data[:, 5]**3 @ np.sum(data[:, 10:13]**2, axis=1))
    if rms <= 0.:
        raise ValueError("Missing gravitational acceleration in the gas wave")
    np.testing.assert_allclose(rms, expected[9], rtol=1e-12, atol=0.,
                               err_msg="Field RMS differs from publication")
    coords = np.column_stack((data[:, 1], np.rint(data[:, 2:5] / data[:, 5, None] - .5)))
    leaves = set(map(tuple, coords))
    if len(leaves) != len(data) or len(np.unique(data[:, 0])) != len(data):
        raise ValueError(f"Duplicated physical or storage leaf address in {path}")
    return data, leaves


def force_inventory(state, gas):
    """Register gravity rows by physical address and verify the local source."""
    levels = state[:,1].astype(int)
    width = np.exp2(-levels)
    xyz = np.floor(state[:,2:5]/width[:,None]).astype(int)
    np.testing.assert_array_equal(levels,state[:,1])
    np.testing.assert_array_equal(width,state[:,5])
    np.testing.assert_array_equal((xyz+.5)*width[:,None],state[:,2:5])
    keys = list(zip(levels,*xyz.T))
    if len(set(keys))!=len(keys) or set(keys)!=gas.keys():
        raise ValueError("Gravity and gas leaves differ")
    volume = width**3
    np.testing.assert_allclose(state[:,6]*volume,[gas[key][0] for key in keys],
                               rtol=1.e-12,atol=0.,err_msg="Stale local gravity source")
    return dict(zip(keys,state[:,10:13]*volume[:,None]))


def force_change(before, after):
    """Volume-average the vector before differencing on the common mesh."""
    old = integrate_on_common_cells(before,after)
    new = integrate_on_common_cells(after,before)
    if old.keys()!=new.keys():
        raise ValueError("Missing common acceleration volumes")
    # On the finer partition hold the coarse acceleration constant.
    # Sum squared differences before any cancellation within a parent.
    squared = dict.fromkeys(old, 0.)
    for fine, other in ((before, after), (after, before)):
        for key, integral in fine.items():
            if fine is after and key in before:
                continue
            region = key
            while region not in other and region[0] > 0:
                region = parent(region)
            if region not in other:
                continue
            vol = 2.**(-3*key[0])
            delta = integral/vol - other[region]*2.**(3*region[0])
            squared[region] += vol * (delta @ delta)
    report = {}
    for name,subset in (("refined",before.keys()-after.keys()),
                        ("coarsened",after.keys()-before.keys()),
                        ("unchanged",before.keys()&after.keys()),("all",old.keys())):
        keys = sorted(old.keys() & subset)
        if not keys:
            report[name] = None
            continue
        volume = np.array([2.**(-3*key[0]) for key in keys])
        left,right = [np.array([field[key] for key in keys])/volume[:,None] for field in (old,new)]
        change = np.linalg.norm(right-left,axis=1)
        rms = np.sqrt((volume@change**2)/volume.sum())
        scale = np.sqrt((volume@np.sum(left**2,axis=1))/volume.sum())
        fine_rms = np.sqrt(sum(squared[key] for key in keys)/volume.sum())
        report[name] = dict(fine_partition_rms_change_code=float(fine_rms), regions=len(keys),volume=float(volume.sum()),rms_change_code=float(rms),
                            max_change_code=float(change.max()),rms_change_over_before=float(rms/scale) if scale else None)
    return report


def verify(run):
    if list(run.glob("output_*")) or list(run.glob("backup_*")):
        raise ValueError("Unexpected full snapshot or backup")
    lines = [row.strip() for row in (run / "run.log").read_text().splitlines() if row.strip()]
    pub = records(iter(lines), "RAR_QUMOND_PUBLICATION_V1", 10)
    updates = records(iter(lines), "RAR_QUMOND_REGRID_V1", 6)
    budget = records(iter(lines), "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
    ends = records(iter(lines), "RAR_QUMOND_EVOLVE_END_V1", 5)
    if (len(ends) != 24 or not len(updates) or len(budget) != len(updates)
            or len(pub) != 1 + len(ends) + len(updates)):
        raise ValueError("Incomplete integration or missing topology changes")
    if not np.array_equal(ends[:, 0], np.arange(len(ends))) or not np.all(np.diff(ends[:, 2]) > 0.):
        raise ValueError("Wrong number or order of completed hierarchy steps")
    np.testing.assert_allclose(ends[:, 2] - ends[:, 1], ends[:, 3], rtol=0., atol=1e-14)
    np.testing.assert_allclose(ends[1:, 1], ends[:-1, 2], rtol=0., atol=1e-14)
    np.testing.assert_allclose(budget[:, :2], updates[:, :2], rtol=0., atol=1e-14)
    if np.max(np.abs(pub[:, 5:7])) > 1e-9 or np.max(np.abs(pub[:, 7])) > 1e-12:
        raise ValueError("Composite force solver or phantom flux failed the residual check")
    if np.max(np.abs(budget[:, 2:])) > 1e-12:
        raise ValueError("Remapping changed the global hydro inventory")
    if min(updates[:, 2:4].sum(axis=0)) <= 0:
        raise ValueError("The regression must exercise both grid creation and destruction")

    publications = sorted(run.glob("composite_epoch_*_leaf.tsv"))
    if len(publications) != len(pub):
        raise ValueError("Number of field exports differs from publication log")
    field = [read_field(path, expected) for path, expected in zip(publications, pub)]
    measured = []
    next_pub = 1
    update_index = 0
    for step, _, time, dt, _ in ends:
        current, leaves = field[next_pub]
        previous, prior_leaves = field[next_pub - 1]
        np.testing.assert_allclose(pub[next_pub, :2], [step, time], rtol=0., atol=1e-14)
        if leaves != prior_leaves:
            raise ValueError("Leaf geometry changed before the second gravity kick")
        kick = np.loadtxt(run / f"gravity_kicks_{int(step):05d}.tsv", ndmin=2)
        if kick.shape != (2*len(current), 17) or not np.isfinite(kick).all():
            raise ValueError("Missing, extra or nonfinite gravity kick records")
        for phase, source in enumerate((previous, current)):
            phase_rows = kick[kick[:, 0] == phase]
            phase_rows = phase_rows[np.argsort(phase_rows[:, 1])]
            source = source[np.argsort(source[:, 0])]
            np.testing.assert_array_equal(phase_rows[:, 1:3], source[:, :2])
            np.testing.assert_allclose(phase_rows[:, 5], .5*dt, rtol=0., atol=1e-14)
            np.testing.assert_array_equal(phase_rows[:, 6:9], source[:, 10:13])
        next_pub += 1
        if update_index == len(updates) or updates[update_index, 0] != step:
            continue
        _, regrid_time, created, destroyed, old_count, new_count = updates[update_index]
        post, post_leaves = field[next_pub]
        np.testing.assert_allclose([pub[next_pub, 0], pub[next_pub, 1], regrid_time], [step, time, time],
                                   rtol=0., atol=1e-14)
        if (leaves == post_leaves or (old_count, new_count) != (len(current), len(post))
                or new_count - old_count != 7 * (created - destroyed)):
            raise ValueError("Grid transaction counts disagree with the change in physical leaves")
        face_path = publications[next_pub].with_name(publications[next_pub].name.replace("_leaf", "_faces"))
        faces = np.loadtxt(face_path, ndmin=2)
        if (faces.shape[1] != 5 or not np.isfinite(faces).all() or np.any(faces[:, 3:] <= 0.)
                or np.any(faces[:, :2] < 1) or np.any(faces[:, :2] > new_count)):
            raise ValueError("Rebuilt face export is invalid")
        gas_base = run / f"gas_regrid_{int(step):05d}"
        remap = compare(gas_base.with_name(gas_base.name + "_before.tsv"),
                        gas_base.with_name(gas_base.name + "_after.tsv"))
        if (remap["epoch"]["step"] != step or abs(remap["epoch"]["time"] - time) > 1e-14
                or remap["epoch"]["boxlen"] != 1. or remap["epoch"]["aexp"] != 1.
                or (remap["leaves_before"], remap["leaves_after"]) != (old_count, new_count)):
            raise ValueError("Conserved gas tables do not match this regrid epoch")
        acceleration = {}
        for direction, state in (("before", current), ("after", post)):
            gas = read_leaf_table(gas_base.with_name(gas_base.name + "_" + direction + ".tsv"))[2]
            acceleration[direction] = force_inventory(state,gas)
            np.testing.assert_allclose(remap["fields"]["uold_1"][f"total_{direction}_code"],
                                       state[:, 5]**3 @ state[:, 6], rtol=1e-12, atol=0.)
        changes = [item["sum_local_absolute_changes_over_initial_magnitude"]
                   for item in remap["fields"].values()]
        if any(change is None or change > 1e-12 for change in changes):
            raise ValueError("Local remap conservation failed")
        jump = force_change(acceleration["before"], acceleration["after"])
        for name, count in (("refined", created), ("coarsened", destroyed)):
            regions = jump[name]["regions"] if jump[name] else 0
            if regions != count:
                raise ValueError("Physical mesh change disagrees with grid counts")
        measured.append(dict(step=int(step), time=time,
                             acceleration=jump,
                             grids_created=int(created), grids_destroyed=int(destroyed),
                             leaves_before=int(old_count), leaves_after=int(new_count), faces_after=len(faces), maximum_local_inventory_residual=max(changes)))
        update_index += 1
        next_pub += 1
    if update_index != len(updates) or next_pub != len(pub):
        raise ValueError("Some topology changes did not match completed steps")
    return dict(steps=len(ends), regrids=measured, maximum_field_residual=float(np.max(abs(pub[:, 5:7]))),
                maximum_inventory_relative_residual=float(np.max(abs(budget[:, 2:]))), full_snapshots=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.run), indent=2, allow_nan=False))
