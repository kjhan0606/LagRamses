"""Check the physical SMBH trajectory, Bondi mass exchange and AGN heat."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records


def inventory(log, name, steps, expected):
    joined = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*", "RAR_NATIVE_SINK_INVENTORY_V1", log)
    rows = records(joined, "RAR_NATIVE_SINK_INVENTORY_V1" + name, 13)
    np.testing.assert_array_equal(rows[:, 0], np.arange(steps))
    if not np.isin(rows[:, 2], expected).all():
        raise ValueError("Unexpected physical sink count in the controlled fixture")
    return rows


def bodies(path, columns, identities, *, empty=False):
    with path.open() as handle:
        rows = [line for line in handle if line.strip() and not line.startswith("#")]
    if not rows and empty:
        return {}
    table = np.loadtxt(rows).reshape(-1, columns)
    np.testing.assert_array_equal(np.sort(table[:, 1]), identities)
    if not np.isfinite(table).all():
        raise ValueError(f"Nonfinite physical sink state in {path}")
    return dict(zip(table[:, 1].astype(int), table))


def audit(root, ranks, steps, mode):
    fresh = mode == "fresh"
    pair = mode == "sink_pair"
    identities = np.arange(1, 3 if pair else 2)
    expected_counts = (0, 1) if fresh else (len(identities),)
    logs = [(root / f"rank_{rank}.log").read_text() for rank in range(ranks)]
    log = logs[0]
    if "Run completed" not in log or re.search(r"failed to converge|NaN/Inf detected|FATAL:", "\n".join(logs), re.I):
        raise ValueError(f"Invalid or incomplete run on {ranks} ranks")
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    changes = records(log, "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
    regridded = set(changes[:, 0].astype(int))
    if bool(regridded) == fresh or len(fields) != 2 * steps + 1 + len(regridded) or ends.shape != (steps, 5):
        raise ValueError("Unexpected evolution epochs or changes of refinement")
    if np.max(fields[:, 5:7]) > 1e-9 or np.max(np.abs(changes[:, 2:]), initial=0.) > 1e-11:
        raise ValueError("Inaccurate QUMOND field or gas remap")

    epochs = sorted(root.glob("sinks_epoch_*.tsv"))
    kicks = sorted(root.glob("sink_step_*.tsv"))
    if len(epochs) != len(fields) or len(kicks) != steps:
        raise ValueError("Incomplete or duplicated physical sink states")
    states = [bodies(path, 13, identities, empty=fresh) for path in epochs]
    motions = [bodies(path, 26, identities, empty=fresh) for path in kicks]
    if not states[-1]:
        raise ValueError("Missing final physical sink")
    for identity in identities:
        index = 0
        for step, receipt in enumerate(motions):
            motion = receipt.get(identity)
            if motion is None:
                if not fresh or identity in states[index] or identity in states[index+1]:
                    raise ValueError("Missing kick for an existing sink")
                index += 2
                continue
            dt = ends[step, 3]
            np.testing.assert_allclose(motion[4], dt, atol=0., rtol=1e-15)
            old, before = (epoch[identity] for epoch in states[index:index + 2])
            x0, v0, a0 = motion[5:8], motion[8:11], motion[11:14]
            half, x1, a1, v1 = motion[14:17], motion[17:20], motion[20:23], motion[23:26]
            np.testing.assert_allclose(old[4:], motion[5:14], atol=1e-14, rtol=0.)
            np.testing.assert_allclose(half, v0 + 0.5 * dt * a0, atol=1e-14, rtol=0.)
            np.testing.assert_allclose(x1, (x0 + dt * half) % 1., atol=1e-14, rtol=0.)
            np.testing.assert_allclose(before[4:], np.r_[x1, half, a1], atol=1e-14, rtol=0.)
            np.testing.assert_allclose(v1, half + 0.5 * dt * a1, atol=1e-14, rtol=0.)
            index += 2
            if step in regridded:
                np.testing.assert_allclose(states[index][identity][3:10], np.r_[before[3], x1, v1], atol=1e-14, rtol=0.)
                index += 1
            np.testing.assert_allclose(states[index][identity][4:7], x1, atol=1e-14, rtol=0.)

    before_birth = inventory(log, "before_creation", steps, expected_counts)
    after_birth = inventory(log, "after_creation", steps, expected_counts)
    before_acc = inventory(log, "before_accretion", steps, expected_counts)
    after_acc = inventory(log, "after_accretion", steps, expected_counts)
    before_heat = inventory(log, "before_feedback", steps, expected_counts)
    after_heat = inventory(log, "after_feedback", steps, expected_counts)
    born = np.flatnonzero(after_birth[:, 2] - before_birth[:, 2] == 1)
    if fresh:
        if len(born) != 1 or after_birth[born[0], 8] <= 0. or before_birth[born[0], 3] <= after_birth[born[0], 3]:
            raise ValueError("A fresh run must create exactly one sink by debiting gas")
        created_step = int(born[0])
        np.testing.assert_array_equal(before_birth[:, 2], np.arange(steps) > created_step)
        np.testing.assert_array_equal(after_birth[:, 2], np.arange(steps) >= created_step)
        np.testing.assert_allclose(np.diff(np.stack((before_birth[:, 3:7]+before_birth[:, 8:12],
                                                   after_birth[:, 3:7]+after_birth[:, 8:12])), axis=0),
                                   0., atol=2e-12, rtol=0.)
        np.testing.assert_array_equal(after_acc[:created_step+1, 8], before_acc[:created_step+1, 8])
        np.testing.assert_array_equal(after_heat[:created_step+1, 7], before_heat[:created_step+1, 7])
    else:
        created_step = None
        np.testing.assert_array_equal(before_birth[:, 2], len(identities))
        np.testing.assert_array_equal(after_birth[:, 2], len(identities))
    events = [entry.replace("RAR_NATIVE_PARTICLE_END_V1", "RAR_QUMOND_EVOLVE_END_V1") for entry in logs]
    acc = np.concatenate([records(entry, "RAR_NATIVE_SINK_ACCRETION_V1", 50) for entry in logs])
    agn = np.concatenate([records(entry, "RAR_AGN_COMMIT_V1", 27, True) for entry in events])
    if len(acc) == 0 or len(agn) == 0 or not np.any(agn[:, 14] > 0.):
        raise ValueError("Missing active Bondi accretion or committed AGN heating")
    np.testing.assert_array_equal(np.unique(acc[:, 3]), identities)
    np.testing.assert_array_equal(acc[:, 4], 18)
    gross, net, radiated = acc[:, 7], acc[:, 8], acc[:, 10]
    np.testing.assert_allclose((acc[:, 11] - acc[:, 29]) * acc[:, 6], gross, atol=4e-15, rtol=1e-8)
    np.testing.assert_allclose(net, gross * (1 - acc[:, 9]), atol=1e-20, rtol=1e-10)
    if np.any(gross < 0.) or np.any(radiated < 0.) or np.any((gross == 0.) != (radiated == 0.)):
        raise ValueError("Invalid Bondi mass transfer or luminosity")
    np.testing.assert_array_equal(np.unique(acc[gross > 0., 3]), identities)
    step = acc[:, 0].astype(int)
    by_step = np.arange(steps)
    np.testing.assert_allclose(before_acc[:, 3] - after_acc[:, 3],
                               np.bincount(step, weights=gross, minlength=steps)[by_step], atol=5e-13, rtol=2e-7)
    np.testing.assert_allclose(after_acc[:, 8] - before_acc[:, 8],
                               np.bincount(step, weights=net, minlength=steps)[by_step], atol=1e-19, rtol=2e-7)
    heat = agn[:, 14]
    np.testing.assert_allclose(after_heat[:, 7] - before_heat[:, 7],
                               np.bincount(agn[:, 0].astype(int), weights=heat, minlength=steps)[by_step],
                               atol=5e-13, rtol=2e-7)
    mass_growth = [float(net[acc[:, 3] == identity].sum()) for identity in identities]
    final_states = [states[-1][identity][3:10].tolist() for identity in identities]
    if pair:
        initial_mass = np.array([states[0][identity][3] for identity in identities])
        final_mass = np.array(final_states)[:, 0]
        np.testing.assert_allclose(final_mass - initial_mass, mass_growth, atol=2e-22, rtol=2e-7)
    return dict(ranks=ranks, steps=steps, mesh_changes=len(changes), created_step=created_step,
                accretion_receipts=len(acc),
                agn_receipts=len(agn), gas_removed=float(gross.sum()), sink_growth=float(net.sum()),
                radiated_energy_erg=float(radiated.sum()), committed_agn_energy=float(heat.sum()),
                final_sink_mass=float(np.array(final_states)[:, 0].sum()),
                sink_identities=identities.tolist(), sink_mass_growth=mass_growth,
                final_sink_states=final_states, max_poisson_residual=float(np.max(fields[:, 5:7])))


if __name__ == "__main__":
    base, steps, mode = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    serial, distributed = [audit(base / f"ranks_{n}/run", n, steps, mode) for n in (1, 4)]
    if mode == "sink_pair":
        reference = np.array(serial["final_sink_states"])
        parallel = np.array(distributed["final_sink_states"])
        np.testing.assert_allclose(parallel[:, 0], reference[:, 0], rtol=2e-8, atol=0.)
        np.testing.assert_allclose(parallel[:, 1:], reference[:, 1:], rtol=0., atol=2e-11)
        np.testing.assert_allclose(distributed["sink_mass_growth"], serial["sink_mass_growth"], rtol=2e-6, atol=1e-21)
        np.testing.assert_allclose(distributed["committed_agn_energy"], serial["committed_agn_energy"], rtol=2e-6, atol=1e-18)
    print(json.dumps([serial, distributed], indent=2))
