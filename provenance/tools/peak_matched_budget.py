"""Separate force and matter terms at the same epoch and compensated radii."""
import hashlib
import json
from pathlib import Path

import numpy as np

norm = np.linalg.norm
radii = (365, 729, 1000)


def load(directory, name):
    root = Path(directory)
    meta = json.loads((root / "summary.json").read_text())
    return meta, np.load(root / name, allow_pickle=False)


def provenance(directory, source, prefix):
    manifest = Path(directory, "inputs.sha256").read_text().splitlines()
    for key in ("summary.json", "vectors.npz"):
        digest = hashlib.sha256(Path(source, key).read_bytes()).hexdigest()
        assert f"{digest}  {prefix}/{key}" in manifest


l_meta, l = load("lcdm", "components.npz")
q_meta, q = load("gas", "direct.npz")
a, amr = load("fixed", "vectors.npz")
b, mond = load("field", "vectors.npz")
provenance("lcdm", "fixed", "fixed")
provenance("gas", "field", "early" if "l14" in b["dx14_pc"] else "q")
for m in (l_meta, q_meta, b):
    np.testing.assert_allclose(m["epoch"], a["epoch"], rtol=1e-11, atol=0)
for x in (q, l, mond):
    np.testing.assert_array_equal(x["centres"], amr["centres"])
for x in (l, q):
    np.testing.assert_array_equal(x["radii"], radii)
assert a["outer_pc"] == b["outer_pc"] == 1458
out = {}
for j, radius in enumerate(radii):
    row = out[radius] = {}
    across = {}
    for level in ("13", "14"):
        np.testing.assert_allclose(a["dx14_pc"]["l"+level], b["dx14_pc"]["q"+level], rtol=1e-7, atol=0)
        L = l["amr"+level][:, j]
        np.testing.assert_array_equal(L, amr[f"l{level}_{radius}"])
        Q = mond[f"q{level}_{radius}"]
        U = q["q"+level][:, j]
        B = l["gas"+level][:, j]
        C = l["direct"+level][:, j]
        A = l["native"+level][:, j]
        assert all(x.shape == (343, 3) and np.isfinite(x).all() for x in (L, Q, U, B, C, A))
        gap = Q - L
        terms = dict(q_minus_same_gas=Q-U, gas_difference=U-B, negative_cdm=-C,
                     assignment=C-A, reconstruction=B+A-L)
        assert norm(sum(terms.values())-gap) < 1e-14*norm(gap)
        budget = {key: dict(projection=np.vdot(x, gap)/norm(gap)**2, relative_norm=norm(x)/norm(gap))
                  for key,x in terms.items()}
        np.testing.assert_allclose(sum(item["projection"] for item in budget.values()), 1, rtol=0, atol=1e-14)
        ratios = dict(q_over_same_gas=norm(Q)/norm(U), gas_ratio=norm(U)/norm(B), lcdm_gas_over_total=norm(B)/norm(L))
        np.testing.assert_allclose(np.prod(list(ratios.values())), norm(Q)/norm(L), rtol=1e-13, atol=0)
        row[level] = dict(q_over_lcdm=norm(Q)/norm(L), factors=ratios, budget=budget,
                          rms_gap=norm(gap)/np.sqrt(len(gap)))
        across[level] = dict(gap=gap, **terms)
    row["relative_resolution_change"] = {
        key: norm(across["13"][key]-x)/norm(x) for key,x in across["14"].items()
    }
print(json.dumps(dict(epoch=a["epoch"], inner_pc=out), allow_nan=False, indent=2))
