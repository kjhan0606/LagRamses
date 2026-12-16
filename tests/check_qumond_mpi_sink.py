"""Check the physical SMBH trajectory, Bondi mass exchange and AGN heat."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records


def inventory(log, name, steps):
    joined = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*", "RAR_NATIVE_SINK_INVENTORY_V1", log)
    rows = records(joined, "RAR_NATIVE_SINK_INVENTORY_V1" + name, 13)
    np.testing.assert_array_equal(rows[:, 0], np.arange(steps))
    np.testing.assert_array_equal(rows[:, 2], 1)
    return rows


def audit(root, ranks, steps):
    logs = [(root / f"rank_{rank}.log").read_text() for rank in range(ranks)]
    log = logs[0]
    if "Run completed" not in log or re.search(r"failed to converge|NaN/Inf detected|FATAL:", "\n".join(logs), re.I):
        raise ValueError(f"Invalid or incomplete run on {ranks} ranks")
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    changes = records(log, "RAR_QUMOND_REGRID_INVENTORY_V1", 20)
    regridded = set(changes[:, 0].astype(int))
    if not regridded or len(fields) != 2 * steps + 1 + len(regridded) or ends.shape != (steps, 5):
        raise ValueError("Missing evolution epochs or changes of refinement")
    if np.max(fields[:, 5:7]) > 1e-9 or np.max(np.abs(changes[:, 2:])) > 1e-11:
        raise ValueError("Inaccurate QUMOND field or gas remap")

    epochs = sorted(root.glob("sinks_epoch_*.tsv"))
    kicks = sorted(root.glob("sink_step_*.tsv"))
    if len(epochs) != len(fields) or len(kicks) != steps:
        raise ValueError("Incomplete or duplicated physical sink states")
    states = np.vstack([np.loadtxt(path).reshape(1, 13) for path in epochs])
    motions = np.vstack([np.loadtxt(path).reshape(1, 26) for path in kicks])
    np.testing.assert_array_equal(states[:, 1], states[0, 1])
    np.testing.assert_array_equal(motions[:, 1], states[0, 1])
    index = 0
    for step, motion in enumerate(motions):
        dt = ends[step, 3]
        np.testing.assert_allclose(motion[4], dt, atol=0., rtol=1e-15)
        old, before = states[index:index + 2]
        x0, v0, a0 = motion[5:8], motion[8:11], motion[11:14]
        half, x1, a1, v1 = motion[14:17], motion[17:20], motion[20:23], motion[23:26]
        np.testing.assert_allclose(old[4:], motion[5:14], atol=1e-14, rtol=0.)
        np.testing.assert_allclose(half, v0 + 0.5 * dt * a0, atol=1e-14, rtol=0.)
        np.testing.assert_allclose(x1, (x0 + dt * half) % 1., atol=1e-14, rtol=0.)
        np.testing.assert_allclose(before[4:], np.r_[x1, half, a1], atol=1e-14, rtol=0.)
        np.testing.assert_allclose(v1, half + 0.5 * dt * a1, atol=1e-14, rtol=0.)
        index += 2
        if step in regridded:
            np.testing.assert_allclose(states[index, 3:10], np.r_[before[3], x1, v1], atol=1e-14, rtol=0.)
            index += 1
        np.testing.assert_allclose(states[index, 4:7], x1, atol=1e-14, rtol=0.)

    before_acc = inventory(log, "before_accretion", steps)
    after_acc = inventory(log, "after_accretion", steps)
    before_heat = inventory(log, "before_feedback", steps)
    after_heat = inventory(log, "after_feedback", steps)
    events = [entry.replace("RAR_NATIVE_PARTICLE_END_V1", "RAR_QUMOND_EVOLVE_END_V1") for entry in logs]
    acc = np.concatenate([records(entry, "RAR_NATIVE_SINK_ACCRETION_V1", 50) for entry in logs])
    agn = np.concatenate([records(entry, "RAR_AGN_COMMIT_V1", 27, True) for entry in events])
    if len(acc) == 0 or len(agn) == 0 or not np.any(agn[:, 14] > 0.):
        raise ValueError("Missing active Bondi accretion or committed AGN heating")
    np.testing.assert_array_equal(acc[:, 3], states[0, 1])
    np.testing.assert_array_equal(acc[:, 4], 18)
    gross, net, radiated = acc[:, 7], acc[:, 8], acc[:, 10]
    np.testing.assert_allclose((acc[:, 11] - acc[:, 29]) * acc[:, 6], gross, atol=4e-15, rtol=1e-8)
    np.testing.assert_allclose(net, gross * (1 - acc[:, 9]), atol=1e-20, rtol=1e-10)
    if np.any(gross <= 0.) or np.any(radiated <= 0.):
        raise ValueError("Invalid Bondi mass transfer or luminosity")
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
    return dict(ranks=ranks, steps=steps, mesh_changes=len(changes), accretion_receipts=len(acc),
                agn_receipts=len(agn), gas_removed=float(gross.sum()), sink_growth=float(net.sum()),
                radiated_energy_erg=float(radiated.sum()), committed_agn_energy=float(heat.sum()),
                final_sink_mass=float(states[-1, 3]), max_poisson_residual=float(np.max(fields[:, 5:7])))


if __name__ == "__main__":
    base, steps = Path(sys.argv[1]), int(sys.argv[2])
    print(json.dumps([audit(base / f"ranks_{n}/run", n, steps) for n in (1, 4)], indent=2))
