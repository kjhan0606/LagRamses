"""Check the limited 19-field update on the recorded octs and all subsequent kicks."""
from pathlib import Path
import json
import numpy as np

run = Path("run")
data = np.loadtxt(run / "oct.tsv")
assert data.shape[1] == 24 and np.isfinite(data).all()
log = (run / "rank_0.log").read_text()
pub = np.array([[float(v) for v in s.split()[:10]] for s in log.split("RAR_QUMOND_PUBLICATION_V1")[1:]])
assert np.isfinite(pub).all() and pub[-1, 0] == 31
assert abs(pub[:, 5:7]).max() < 1e-9
entries = []
for step in np.unique(data[:, 0]).astype(int):
    rows = data[data[:, 0] == step]
    assert len(rows) == len(np.unique(rows[:, 2])) == 64
    defects = []
    for grid in np.unique(rows[:, 1]):
        octet = rows[rows[:, 1] == grid]
        assert len(octet) == 8
        delta = octet[:, 5:]
        if min(octet[:, 3]) > 0:
            assert not np.any(delta)
        defects.append(abs(delta.sum(axis=0)))
    defects = np.max(defects, axis=0)
    assert max(defects) < 1e-11
    affected = rows[rows[:, 3] <= 0]
    if step == 25:
        affected = affected[np.argsort(affected[:, 2])]
        ref = json.loads(Path("one_step.json").read_text())
        np.testing.assert_array_equal(affected[:, 2], ref["bad"])
        np.testing.assert_allclose(affected[:, 3], ref["final"], atol=1e-16, rtol=0)
        np.testing.assert_allclose(affected[:, 4], ref["paired"]["all_local"]["affected"], atol=1e-16, rtol=0)
    kick = np.loadtxt(run / f"gravity_kicks_{step:05d}_rank00002.tsv")
    k = kick[(kick[:, 0] == 0) & (kick[:, 2] == 6)]
    k = k[np.argsort(k[:, 1])]
    rows = rows[np.argsort(rows[:, 2])]
    np.testing.assert_array_equal(rows[:, 2], k[:, 1])
    for p in [9, 13]:
        eth = k[:, p+3] - 0.5 * (k[:, p:p+3]**2).sum(axis=1) / k[:, 4]
        assert min(eth) > 0
        np.testing.assert_allclose(rows[:, 4], eth, atol=1e-16, rtol=0)
    entries.append(dict(step=int(step)+1, flagged=len(affected), changed=int(np.any(rows[:, 5:]!=0, axis=1).sum()),
                        before=min(rows[:, 3]), after=min(rows[:, 4]), max_oct_defect=max(defects)))
assert [r["step"] for r in entries if r["flagged"]][0] == 26 and entries[-1]["step"] == 32
print(json.dumps(dict(max_residual=abs(pub[:, 5:7]).max(), steps_with_level6=len(entries),
                      min_heat=min(x["after"] for x in entries), updates=entries), indent=2, allow_nan=False))
