"""Verify distributed field publication, kicks, and regrid ordering."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records


def read_epochs(run, ranks):
    epochs = {}
    for path in sorted(run.glob("composite_epoch_*_leaf.tsv")):
        parts = path.stem.split("_")
        rank = int(parts[3].removeprefix("rank")) if ranks > 1 else 1
        table = np.loadtxt(path, ndmin=2)
        if not np.isfinite(table).all() or np.any(table[:, 6] <= 0):
            raise ValueError(f"invalid gas state in {path}")
        epochs.setdefault(int(parts[2]), {})[rank] = table[table[:, 0].argsort()]
    result = []
    for epoch, tables in epochs.items():
        if epoch != len(result) or sorted(tables) != list(range(1, ranks + 1)):
            raise ValueError(f"incomplete publication {run} {epoch}")
        joined = np.concatenate(list(tables.values()))
        geometry = np.column_stack((joined[:, 1], np.rint(joined[:, 2:5] / joined[:, 5, None] - .5)))
        order = np.lexsort(geometry.T)
        if len(np.unique(geometry, axis=0)) != len(geometry):
            raise ValueError(f"duplicate owned leaf in {run} {epoch}")
        weights = joined[:, 5]**3
        np.testing.assert_allclose(weights.sum(), 1., atol=1e-14, rtol=0.)
        for field in (7, 8, 9):
            if abs(weights @ joined[:, field]) > 1e-12 * (weights @ abs(joined[:, field])):
                raise ValueError(f"noncanonical periodic field in {run} {epoch} column {field}")
        result.append((tables, geometry[order], joined[order, 5:]))
    return result


def verify(run, ranks, steps, adaptive):
    log = (run / "run.log").read_text()
    if ("Run completed" not in log
            or re.search(r"failed to converge|NaN/Inf detected|QUMOND .*failed|FATAL:", log, re.I)
            or any(run.glob("output_*")) or any(run.glob("backup_*"))):
        raise ValueError(f"incomplete or nonphysical evolution in {run}")
    begin = records(log, "RAR_QUMOND_EVOLVE_BEGIN_V1", 5)
    end = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    publication = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    if len(begin) == steps + 1:
        # update_time can observe nstepmax after the next CFL calculation.
        np.testing.assert_allclose(begin[-1, :2], [steps, end[-1, 2]], atol=1e-14, rtol=0.)
        begin = begin[:-1]
    if len(begin) != steps or len(end) != steps or np.max(abs(publication[:, 5:7])) > 1e-9:
        raise ValueError(f"bad evolution count or Poisson residual in {run}")
    np.testing.assert_array_equal(begin[:, 0], np.arange(steps))
    np.testing.assert_array_equal(end[:, 0], np.arange(steps))
    np.testing.assert_allclose(begin[:, 1], end[:, 1], atol=1e-14, rtol=0.)
    np.testing.assert_allclose(begin[:, 3], begin[:, 1], atol=1e-14, rtol=0.)
    np.testing.assert_array_equal(begin[:, 2], end[:, 3])
    np.testing.assert_allclose(end[:, 2], end[:, 1] + end[:, 3], atol=1e-14, rtol=0.)
    np.testing.assert_allclose(end[1:, 1], end[:-1, 2], atol=1e-14, rtol=0.)
    np.testing.assert_allclose(end[:, 4], end[0, 4], atol=0., rtol=1e-12)
    if np.max(abs(publication[:, 7])) > 1e-12:
        raise ValueError(f"nonconservative phantom source in {run}")

    if ranks == 1:
        native_updates = records(log, "RAR_QUMOND_REGRID_V1", 6)
        updates = native_updates[:, [0, 1, 4, 5]]
    else:
        updates = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    if adaptive != bool(len(updates)):
        raise ValueError(f"unexpected regrid count in {run}")
    inventory = records(log, "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
    np.testing.assert_allclose(inventory[:, :2], updates[:, :2], atol=1e-14, rtol=0.)
    inventory_error = float(np.max(abs(inventory[:, 2:]), initial=0.))
    if inventory_error > 1e-12:
        raise ValueError(f"nonconservative gas regrid in {run}")
    update_by_step = {int(row[0]): row for row in updates}
    if len(update_by_step) != len(updates) or len(publication) != 1 + steps + len(updates):
        raise ValueError(f"extra or absent gravity epochs in {run}")
    epochs = read_epochs(run, ranks)
    if len(epochs) != len(publication):
        raise ValueError(f"missing field exports in {run}")

    kick_count = 0
    index = 0
    for step in range(steps):
        np.testing.assert_allclose(publication[index:index+2, 1], [end[step, 1], end[step, 2]], atol=1e-14, rtol=0.)
        for rank in range(1, ranks + 1):
            suffix = f"_rank{rank:05d}" if ranks > 1 else ""
            a = np.loadtxt(run / f"gravity_kicks_{step:05d}{suffix}.tsv", ndmin=2)
            kick_count += len(a)
            first, second = (fields[0][rank] for fields in epochs[index:index+2])
            np.testing.assert_array_equal(first[:, :6], second[:, :6])
            if a.shape != (2*len(first), 17) or not np.isfinite(a).all():
                raise ValueError(f"missing kick records in {run} {rank} {step}")
            for phase, state in enumerate((first, second)):
                kicks = a[a[:, 0] == phase]
                kicks = kicks[kicks[:, 1].argsort()]
                np.testing.assert_array_equal(kicks[:, 1:3], state[:, :2])
                # The run log uses list-directed formatting and the kick
                # table uses an explicit scientific format.
                np.testing.assert_allclose(kicks[:, 5], .5*end[step, 3], rtol=2e-15)
                np.testing.assert_array_equal(kicks[:, 6:9], state[:, 10:13])
                np.testing.assert_allclose(kicks[:, 3], state[:, 6], rtol=2e-14)
                impulse = kicks[:, 3, None] * kicks[:, 5, None] * kicks[:, 6:9]
                np.testing.assert_allclose(kicks[:, 13:16], kicks[:, 9:12]+impulse, rtol=2e-13, atol=2e-16)
                thermal_before = kicks[:, 12] - np.sum(kicks[:, 9:12]**2, axis=1)/(2*kicks[:, 4])
                thermal_after = kicks[:, 16] - np.sum(kicks[:, 13:16]**2, axis=1)/(2*kicks[:, 4])
                if np.any(thermal_before <= 0.) or np.any(thermal_after <= 0.):
                    raise ValueError(f"nonpositive internal energy during kick in {run}")
                np.testing.assert_allclose(thermal_after, thermal_before, rtol=2e-12)
        index += 1
        if step in update_by_step:
            _, time, before, after = update_by_step[step]
            np.testing.assert_allclose(publication[index:index+2, 1], time, atol=1e-14, rtol=0.)
            np.testing.assert_array_equal(publication[index:index+2, 2], [before, after])
            index += 1
    return dict(steps=steps, regrids=len(updates), kicks=kick_count, final_leaves=int(publication[-1, 2]),
                largest_regrid_inventory_error=inventory_error,
                max_residual=float(abs(publication[:, 5:7]).max())), updates, end, epochs


def compare(root, name, steps):
    one, update, end, states = verify(root / f"{name}_1", 1, steps, name == "adaptive")
    four, distributed_update, distributed_end, distributed_states = verify(root / f"{name}_4", 4, steps, name == "adaptive")
    np.testing.assert_allclose(update, distributed_update, rtol=0., atol=1e-13)
    np.testing.assert_allclose(end, distributed_end, rtol=0., atol=1e-12)
    error = np.zeros(8)
    for (_, geom, fields), (_, other_geom, other_fields) in zip(states, distributed_states, strict=True):
        np.testing.assert_array_equal(geom, other_geom)
        peak = np.maximum(abs(fields).max(axis=0), np.finfo(float).tiny)
        error = np.maximum(error, (abs(fields-other_fields)/peak).max(axis=0))
    if error[1] > 3e-9 or np.max(error[2:]) > 3e-6:
        raise ValueError(f"distributed density or force difference in {name}: {error}")
    return dict(serial=one, distributed=four, max_relative_by_field=error.tolist())


if __name__ == "__main__":
    root = Path(sys.argv[1])
    print(json.dumps({name: compare(root,name,steps) for name, steps in (("fixed", 2), ("adaptive", 24))},
                     indent=2, allow_nan=False))
