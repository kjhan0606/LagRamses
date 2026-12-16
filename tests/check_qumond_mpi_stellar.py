"""Check MPI stellar identity, motion, and gas and stellar mass exchange."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from check_qumond_cosmo_step import records
from check_qumond_cosmo_stellar import birth_chemistry, exchanges, material_balance


def particles(root, pattern, columns, ranks):
    files = sorted(root.glob(pattern))
    if len(files) != ranks:
        raise ValueError(f"Missing rank exports for {pattern}")
    rows = {}
    for path in files:
        rank = int(path.stem.rsplit("_rank", 1)[1]) if ranks > 1 else 1
        with path.open() as handle:
            lines = [line for line in handle if line.strip() and not line.startswith("#")]
        if not lines:
            continue
        data = np.loadtxt(lines, ndmin=2)
        if data.shape[1] != columns or not np.isfinite(data).all():
            raise ValueError(f"Invalid particle state in {path}")
        for row in data:
            identity = int(row[1])
            if identity <= 0 or row[1] != identity or identity in rows:
                raise ValueError("Duplicate or invalid physical stellar ID")
            rows[identity] = rank, row
    return rows


def audit(root, ranks, steps, adaptive):
    logs = [(root / f"rank_{rank}.log").read_text() for rank in range(ranks)]
    log = logs[0]
    if "Run completed" not in log or re.search(r"failed to converge|NaN/Inf detected|FATAL:", "\n".join(logs), re.I):
        raise ValueError(f"Invalid or incomplete run on {ranks} ranks")
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    changes = records(log, "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
    regridded = set(changes[:, 0].astype(int))
    if len(changes) != len(regridded) or not regridded <= set(range(steps)):
        raise ValueError("Unexpected regrid schedule")
    if adaptive != bool(regridded):
        raise ValueError("Unexpected mesh topology history")
    if fields.shape != (2 * steps + 1 + len(changes), 10) or ends.shape != (steps, 5):
        raise ValueError("Invalid QUMOND epoch sequence")
    if np.max(fields[:, 5:7]) > 1e-9 or np.max(np.abs(changes[:, 2:]), initial=0.) > 1e-11:
        raise ValueError("Inaccurate Poisson solve or gas remap")

    # Every rank records the particle kick before its stellar source events.
    events = [entry.replace("RAR_NATIVE_PARTICLE_END_V1", "RAR_QUMOND_EVOLVE_END_V1") for entry in logs]
    commits = np.concatenate([records(entry, "RAR_STELLAR_COMMIT_V1", 28, True) for entry in events])
    elements = np.concatenate([records(entry, "RAR_STELLAR_ELEMENT_V1", 9, True) for entry in events])
    births = np.concatenate([records(entry, "RAR_STELLAR_BIRTH_V1", 13) for entry in logs])
    totals = exchanges(commits, elements)
    log = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    inventories = {}
    for label in ("before_native_return", "after_native_return", "before_native_birth", "after_native_birth"):
        batch = records(log, "RAR_GLOBAL_INVENTORY_V1" + label, 33)
        np.testing.assert_array_equal(batch[:, 0], np.arange(steps))
        if np.any(batch[:, 22:24]) or np.any(batch[:, 26:]):
            raise ValueError("Nonstellar particles or particles listed more than once")
        inventories[label] = batch[:, 3:]
    _, chemistry = birth_chemistry("\n".join(logs), births, inventories)
    material_balance(inventories, commits, chemistry)

    suffix = "_rank*" if ranks > 1 else ""
    epochs = [particles(root, f"particles_epoch_{epoch:05d}{suffix}.tsv", 13, ranks) for epoch in range(len(fields))]
    migrated = wrapped = 0
    index = 0
    remapped_stars = 0
    for step in range(steps):
        old, before = epochs[index:index + 2]
        index += 2
        if step in regridded:
            remap = epochs[index]
            if set(remap) != set(before):
                raise ValueError("A stellar identity changed during regridding")
            for identity, (rank, values) in remap.items():
                old_rank, prior = before[identity]
                if rank != old_rank:
                    raise ValueError("Regridding moved a star to another owner")
                np.testing.assert_array_equal(values[:7], prior[:7])
            remapped_stars += len(remap)
            index += 1
        after = epochs[index]
        motion = particles(root, f"particle_step_{step:05d}{suffix}.tsv", 26, ranks)
        born = {int(row[3]): row for row in births if row[0] == step}
        if set(old) != set(before) or set(old) != set(motion) or set(born) & set(old):
            raise ValueError("Stellar identities changed within the common-time kick")
        if set(after) != set(old) | set(born):
            raise ValueError("Stars vanished or were duplicated while moving between ranks")
        for identity, (rank, row) in motion.items():
            if rank != old[identity][0] or rank != before[identity][0]:
                raise ValueError("Stellar owner changed before the second kick")
            dt = ends[step, 3]
            x0, v0, a0 = row[5:8], row[8:11], row[11:14]
            half, x1, a1, v1 = row[14:17], row[17:20], row[20:23], row[23:26]
            np.testing.assert_allclose(row[4], dt, atol=0., rtol=1e-15)
            np.testing.assert_allclose(old[identity][1][4:], row[5:14], atol=1e-14, rtol=0.)
            np.testing.assert_allclose(half, v0 + 0.5 * dt * a0, atol=1e-14, rtol=0.)
            np.testing.assert_allclose(x1, (x0 + dt * half) % 1., atol=1e-14, rtol=0.)
            np.testing.assert_allclose(before[identity][1][4:], np.r_[x1, half, a1], atol=1e-14, rtol=0.)
            np.testing.assert_allclose(v1, half + 0.5 * dt * a1, atol=1e-14, rtol=0.)
            np.testing.assert_allclose(after[identity][1][4:10], np.r_[x1, v1], atol=1e-14, rtol=0.)
            if step in regridded:
                np.testing.assert_allclose(remap[identity][1][7:10], v1, atol=1e-14, rtol=0.)
            migrated += rank != after[identity][0]
            wrapped += bool(np.any(abs(x1 - x0) > 0.5))
            if not 0 <= after[identity][1][3] <= row[3] == old[identity][1][3] == before[identity][1][3]:
                raise ValueError("Stellar mass changed during a kick or increased in stellar return")
        for identity, birth in born.items():
            np.testing.assert_allclose(after[identity][1][[3, 7, 8, 9]], birth[[6, 9, 10, 11]], atol=1e-14, rtol=0.)
        for label, states in (("before_native_return", before), ("after_native_birth", after)):
            np.testing.assert_allclose(inventories[label][step, 21:23],
                                       [len(states), sum(row[3] for _, row in states.values())],
                                       atol=1e-14, rtol=1e-12)

    pre, post = inventories["before_native_return"], inventories["after_native_birth"]
    combined = np.r_[pre[0, 0] + pre[0, 22], post[:, 0] + post[:, 22]]
    np.testing.assert_allclose(combined, combined[0], atol=0., rtol=1e-12)
    return dict(ranks=ranks, stars=len(epochs[-1]), migrated_base_owners=migrated, periodic_wraps=wrapped,
                regrid_events=len(changes), stars_in_remaps=remapped_stars,
                max_relative_remap_error=float(np.max(np.abs(changes[:, 2:]), initial=0.)),
                max_poisson_residual=float(np.max(fields[:, 5:7])),
                relative_combined_mass_error=float(np.max(abs(combined / combined[0] - 1))),
                **totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--mode", choices=("stationary", "drift", "adaptive"), default="stationary")
    args = parser.parse_args()
    result = [audit(args.base / f"ranks_{n}/run", n, args.steps, args.mode == "adaptive") for n in (1, 4)]
    if args.mode != "stationary" and (not result[1]["migrated_base_owners"] or not result[1]["periodic_wraps"]):
        raise ValueError("The four-rank drift must cross a rank interface and the periodic boundary")
    if args.mode == "adaptive" and not result[1]["stars_in_remaps"]:
        raise ValueError("At least one existing star must survive a distributed mesh change")
    print(json.dumps(result, indent=2))
