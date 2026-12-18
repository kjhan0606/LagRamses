"""Eulerian parent-grid flow at preselected peaks, never a galaxy circular speed."""
import json
from pathlib import Path

import numpy as np

from peak_limit_thermal import N, read


def inward(velocity, xyz, offset):
    # Average the six inward peculiar velocity components. Opposite directions
    # remove any uniform translation without estimating a centre velocity.
    terms = []
    for axis, direction in enumerate(np.eye(3, dtype=int)):
        left = tuple(((xyz - offset*direction) % N).T)
        right = tuple(((xyz + offset*direction) % N).T)
        terms.append(velocity[left][:, axis]-velocity[right][:, axis])
    return np.sum(terms, axis=0)/6


def evaluate(label, sites, *, model=None):
    report = json.loads(Path(label, "summary.json").read_text())
    assert report["sites_xyz"] == sites.tolist() and report["leaves"] == N**3
    gas, (a, om, ob, box, h0, _) = read(label)
    assert om > 2*ob if (model or label) == "lcdm" else abs(om-ob) < 1e-7
    gas = gas.reshape(N, N, N, 5)
    rho = gas[..., 0]
    contrast = rho[tuple(sites.T)]/rho.mean() - 1
    np.testing.assert_allclose(contrast, report["final"]["contrast"], rtol=1e-9, atol=1e-12)
    initial = np.array(report["initial"]["contrast"])
    assert initial.shape == contrast.shape
    values = {"initial_delta": initial, "final_delta": contrast, "change": contrast-initial,
              "T_over_mu_K": gas[..., 4][tuple(sites.T)]}
    for offset in (1, 2):
        values[f"inward_{offset}_kms"] = inward(gas[..., 1:4], sites, offset)
    return [a, box, h0, ob], values


if __name__ == "__main__":
    case = json.loads(Path("lcdm/selection.json").read_text())["cases"][0]
    xyz = np.asarray(case["sites"])
    assert case["seed"] == 0 and xyz.shape == (54, 3) and len(np.unique(xyz, axis=0)) == 54
    assert np.all((xyz >= 0) & (xyz < N))
    # Check periodic wrapping, sign, normalization and bulk translation.
    v = np.broadcast_to(np.array([2., 3., 4.]), (N, N, N, 3)).copy()
    for axis, e in enumerate(np.eye(3, dtype=int)):
        v[tuple(e)][axis] -= 1
        v[tuple(-e)][axis] += 1
    np.testing.assert_array_equal(inward(v, np.zeros((1, 3), dtype=int), 1), [1.])
    del v
    meta, l = evaluate("lcdm", xyz)
    other, q = evaluate("qumond", xyz)
    np.testing.assert_allclose(meta, other, rtol=1e-10, atol=0)
    out = {"a": meta[0], "cell_comoving_mpc_h": meta[1]/N, "sites": xyz.tolist(),
           "scope": "One seed, fixed positions selected in the initial baryon-only field. Different backgrounds and ICs.",
           "models": {}, "opposite_signs": {}}
    for name, values in (("lcdm", l), ("qumond", q)):
        out["models"][name] = {k: x.tolist() for k, x in values.items()}
    for key in ("change", "inward_1_kms", "inward_2_kms"):
        out["opposite_signs"][key] = int(np.count_nonzero(q[key]*l[key] < 0))
    print(json.dumps(out, indent=2, allow_nan=False))
