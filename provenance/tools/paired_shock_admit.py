"""Conservation and admission checks for the supercomoving planar controls."""
import json
from pathlib import Path
import sys
import numpy as np
from paired_dual_audit import budget, phases
from paired_shear_audit import check_force
from paired_shock_ic import speed, STEPS
from paired_sonic import entropy
from paired_step_inventory import verify


def check(folder, base, box, kind, steps, full_steps=STEPS):
    if full_steps not in (STEPS, 240) or steps not in (2, full_steps):
        raise ValueError("Unexpected planar run length")
    run = folder/"run"
    log = (run/"run.log").read_text()
    if any(list(run.glob(p)) for p in ("output_*", "backup_*", "*.h5")):
        raise ValueError("Unexpected dump")
    check_force(log, base, steps)
    hist, entry = phases(log, steps, base)
    audit, track = budget(hist, entry)
    inv = verify(log, folder, "shear", steps=steps, base=base, box_mpc_h=box/1000)
    raw = np.fromfile(run/"gas_base.bin", "<f8").reshape(steps+1, 4105)
    np.testing.assert_array_equal(raw[:, 0], np.arange(steps+1))
    assert np.isfinite(raw).all() and np.min(raw[:, 4:]) > 0.
    assert np.all(np.diff(raw[:, 1:4], axis=0)>0)
    assert np.max(np.diff(raw[:, 1])/raw[:-1, 1]) < .00076
    starts = inv["records"][::2]
    np.testing.assert_allclose(raw[:, 1], [r["a"] for r in starts], atol=5.e-16, rtol=0)
    scale = entry[0, :, 0].sum()
    np.testing.assert_allclose(entry[:, :, :5].sum(1), [r["gas"] for r in starts],
                               rtol=3.e-11, atol=3.e-13*scale)
    np.testing.assert_allclose(raw[:, 9:].mean(1), inv["reference"][0], atol=0., rtol=2.e-12)
    leaves = np.fromfile(run/"entropy.bin", "<f8").reshape(-1, 8)
    assert np.isfinite(leaves).all()
    audit.update(entropy(leaves[:, :5], steps, entry, base=base, ordered=(base == 6)))
    states = []
    for i in (0, steps):
        a = leaves[leaves[:, 0] == i]
        a = a[np.lexsort((a[:, 2], a[:, 1]))]
        lev, key = a[:, 1:3].astype(int).T
        vol = 8.**(-lev)
        rho = a[:, 3]
        state = a[:, [3, 5, 6, 7, 4]].copy()
        state[:, 4] += .5*np.sum(state[:, 1:4]**2, axis=1)/rho
        np.testing.assert_allclose(vol@state, entry[i, :, :5].sum(0), atol=3.e-13*scale, rtol=3.e-12)
        states.append(a)
    initial, final = states
    np.testing.assert_array_equal(initial[:, 1:3], final[:, 1:3])
    n = 2**base
    unit = float(np.float32(67.36))*float(np.float32(box/1000/.6736/n))*n/float(np.float32(.02))
    x = (key % (2**lev) + .5) / (2**lev)
    np.testing.assert_allclose(initial[:, 3], float(np.float32(.0493017))/float(np.float32(.315)),
                               atol=0., rtol=2.e-12)
    np.testing.assert_allclose(initial[:, 4], initial[:, 4].mean(), atol=0., rtol=3.e-11)
    np.testing.assert_allclose(unit * initial[:, 5:] / initial[:, 3, None],
                               speed(x, kind).T.astype("<f4"), rtol=2.e-7, atol=1.e-8)
    energy = entry[:, :, 4].sum(1)
    drift = np.max(abs(energy-energy[0]-track[:, 2]*energy[0]))/energy[0]
    if drift > 1.e-9:
        raise ValueError("Energy changes not explained by the replacement step")
    momentum = entry[:, :, 1:4].sum(1)
    momentum_change = np.max(abs(momentum-momentum[0]))/entry[0, :, 6].sum()
    assert momentum_change < 1.e-9
    t = raw[:, 6:8] * raw[:, 8:9]
    assert 33.89 < t[0, 0] < 33.91
    audit.update(base=n, box=box, kind=kind, steps=steps, z=1./raw[-1, 1]-1.,
                 dt=raw[-1, 2]-raw[0, 2], unit=unit, min_T_mu=t.min(), max_T_mu=t.max(),
                 min_density=raw[:, 4].min(), max_density=raw[:, 5].max(),
                 mass_drift=max(map(abs, inv["relative_gas_mass_change"])),
                 momentum_error=momentum_change, accounted_energy_error=drift)
    assert audit["mass_drift"] < 3.e-11
    if steps == full_steps:
        early = folder.parent/"n2/run"
        np.testing.assert_array_equal(raw[:3], np.fromfile(early/"gas_base.bin", "<f8").reshape(3, 4105))
        early_hist = phases((early/"run.log").read_text(), 2, base)[0]
        np.testing.assert_array_equal(hist[:2], early_hist)
        np.savez_compressed(folder/"transport.npz", first=initial[:, 1:], last=final[:, 3:],
                            clock=raw[:, :4], history=hist, end=entry[-1])
    print(json.dumps(audit, indent=2, allow_nan=False))


if __name__ == "__main__":
    path, lev, box, kind, steps, *extra = sys.argv[1:]
    check(Path(path), int(lev), int(box), kind, int(steps), *map(int, extra))
