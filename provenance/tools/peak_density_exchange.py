"""Compare changes and final gas fields separately in a fixed Eulerian region."""
import json
from pathlib import Path

import h5py
import numpy as np

from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_exchange_continuity import compare, predictions
from peak_seed_force_audit import read


def describe(x, reference):
    """Compare amplitudes, directions and mismatch including the cross term."""
    norm = np.linalg.norm
    scale = norm(reference)
    assert scale > 0
    amplitude = norm(x) / scale
    projection = (x @ reference) / scale**2
    distance = norm(x - reference) / scale
    np.testing.assert_allclose(distance**2, 1 + amplitude**2 - 2 * projection, atol=1e-13, rtol=1e-12)
    return dict(rms=norm(x) / np.sqrt(x.size), relative_amplitude=amplitude, projection=projection,
                cosine=projection / amplitude if amplitude > 0 else None, relative_distance=distance)


def measure(f):
    q, n, qs, ns, l, b0, l0 = [f[k] for k in ("q", "n", "qs", "ns", "l", "b0", "l0")]
    dl = l - l0
    gravity, exchanged = q - n, qs - ns
    interaction = exchanged - gravity
    np.testing.assert_allclose(interaction, (qs - q) - (ns - n), atol=1e-15, rtol=1e-10)
    # Exact field identity, including the change under Newtonian baryon evolution.
    terms = {"initial": b0 - l0, "relative_newtonian_change": (n - b0) - dl, "gravity": gravity}
    gap = q - l
    np.testing.assert_allclose(sum(terms.values()), gap, atol=1e-15, rtol=1e-12)
    budget = {k: describe(v, gap) for k, v in terms.items()}
    np.testing.assert_allclose(sum(x["projection"] for x in budget.values()), 1, atol=1e-12, rtol=0)
    return dict(gap_rms=np.std(gap), gap_terms=budget, lcdm_change_rms=np.std(dl),
                final_vs_lcdm={k: describe(f[k], l) for k in ("q", "n", "qs", "ns")},
                change_vs_lcdm_change={k: describe(f[k] - b0, dl) for k in ("q", "n", "qs", "ns")},
                effects_vs_lcdm_change={k: describe(x, dl) for k, x in {
                    "gravity": gravity, "gravity_exchanged": exchanged, "interaction": interaction,
                    "velocity_q": qs - q, "velocity_n": ns - n}.items()})


def controls():
    x = np.array([1., -1., 0., 0.])
    y = np.array([0., 0., 1., -1.])
    trial = dict(b0=y, l0=x, q=2*y, n=y, qs=2*y+x, ns=y+x, l=2*x)
    row = measure(trial)
    assert row["effects_vs_lcdm_change"]["interaction"]["rms"] == 0
    assert row["change_vs_lcdm_change"]["ns"]["relative_distance"] == 0
    assert row["final_vs_lcdm"]["ns"]["relative_distance"] > 0
    trial["qs"] -= 2*x
    np.testing.assert_allclose(measure(trial)["effects_vs_lcdm_change"]["interaction"]["projection"], -2)


def run():
    controls()
    target = .01007596192292711
    original = json.loads(Path("reference.json").read_text())["rows"]
    data = {"b0": read("q").astype(float), "l0": read("l").astype(float)}
    for name in ("q", "n", "qs", "ns", "l"):
        root = Path(name)
        logs = [(root / f"rank_{i}.log").read_text() for i in range(8 if name == "l" else 16)]
        reject_negative_internal_energy(logs)
        if name != "l":
            assert not any("REGRID_V1" in log for log in logs)
        else:
            with h5py.File(root / "output_00001/data_00001.h5") as h:
                assert h["header"].attrs["nstep_coarse"].item() == 9
        a, data[name] = snapshot(name[0], 1, 8, root=root)
        np.testing.assert_allclose(a, target, atol=0, rtol=1e-10)
    clocks = predictions(data)
    rows = {}
    for count in (32, 16, 8):
        side = 128 // count
        xyz = np.indices((count,) * 3).reshape(3, -1).T
        basis = np.linalg.qr(np.column_stack((np.ones(len(xyz)), xyz - xyz.mean(0))), mode="reduced")[0]
        block = {}
        for name, cube in data.items():
            avg = cube.reshape(count, side, count, side, count, side).mean((1, 3, 5)).ravel()
            block[name] = avg - avg.mean()
        rows[count] = {"comoving_kpc_h": side * 100000 / 16384}
        for method in ("centered", "detrended"):
            if method == "detrended":
                block = {k: v - basis @ (basis.T @ v) for k, v in block.items()}
            ref = original[str(count)][method]
            for name in ("q", "n", "l"):
                seed = block["l0" if name == "l" else "b0"]
                np.testing.assert_allclose(
                    [np.std(seed), np.std(block[name]), np.std(block[name] - seed)],
                    [ref[name][k] for k in ("initial_rms", "final_rms", "change_rms")], rtol=1e-8, atol=1e-17)
            rows[count][method] = measure(block)
            rows[count][method]["continuity"] = compare(block, describe)
    print(json.dumps(dict(a=target, cells_per_axis=128, rows=rows, delta_tau=clocks,
                          scope="Fixed volume at matched expansion factor. Velocity exchange is artificial."),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
