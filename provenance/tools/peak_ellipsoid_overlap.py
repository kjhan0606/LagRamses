"""Compare accelerations at exactly the same pre-hydro positions across zoom regions."""
from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import runpy

import numpy as np


def measure(root):
    work = Path.cwd()
    stream = io.StringIO()
    try:
        os.chdir(root)
        with redirect_stdout(stream):
            data = runpy.run_path(str(work / "pair.py"))
    finally:
        os.chdir(work)
    return data, json.loads(stream.getvalue())


def change(x, y):
    assert x.shape == y.shape and x.shape[1:] == (8, 3)
    scale = rms(x)
    cosine = np.mean(np.sum(x*y, axis=-1)) / (scale*rms(y))
    assert abs(cosine) < 1 + 1.e-12
    return dict(old=scale, new=rms(y), difference=rms(y-x),
                relative=rms(y-x)/scale, cosine=cosine)


def channels(data, selection):
    q, n, l = [data["forces"][m][selection] for m in "qnl"]
    return dict(q=q, n=n, l=l, q_minus_n=q-n, q_minus_l=q-l, n_minus_l=n-l)


def compare(use):
    a = channels(old, use)
    b = channels(new, take[use])
    expanded_mask = np.zeros(len(new["depth"]), dtype=bool)
    expanded_mask[take[use]] = True
    result = dict(octets=int(use.sum()),
                  old=old["report"](use), new=new["report"](expanded_mask))
    assert result["old"]["octets"] == result["new"]["octets"] == result["octets"]
    for key, func in (("bulk_removed", old["centre"]), ("within_octet", old["internal"])):
        result[key] = {k: change(func(a[k]), func(b[k])) for k in a}
    return result


old, previous = measure("sphere")
assert previous == json.loads(Path("sphere/summary.json").read_text())
new, expanded = measure(".")
np.testing.assert_allclose(new["units"], old["units"], rtol=1.e-12, atol=0)
rms = old["rms"]
offsets = np.asarray(json.loads(Path("shift.json").read_text())["shift"])
assert offsets.shape == (2, 3)
for folder, offset in zip(("sphere/l", "l"), offsets):
    np.testing.assert_array_equal(json.loads(Path(folder, "coverage.json").read_text())["shift"], offset)


def original(data, offset):
    return (data["reference"].reshape(-1, 8, 3) - 64*offset) % 16384


xyz = original(old, offsets[0])
xyz2 = original(new, offsets[1])
assert xyz.shape == (17568, 8, 3)
key = np.ravel_multi_index(xyz2[:, 0].T, (16384,)*3)
order = np.argsort(key)
assert (np.diff(key[order]) > 0).all()
take = order[np.searchsorted(key[order], np.ravel_multi_index(xyz[:, 0].T, (16384,)*3))]
np.testing.assert_array_equal(xyz2[take], xyz)
assert (new["depth"][take] >= old["depth"]).all()
distance = (xyz[:, 0]//64 - [15, 226, 88] + 128) % 256 - 128
central = np.sum(distance**2, axis=1) <= 1
assert central.sum() == 7*8**3
regions = dict(old["bands"], central=central)
parents = np.loadtxt("source.csv", skiprows=1, delimiter=",", dtype=int)
assert len(np.unique(parents, axis=0)) == len(parents) == 50
codes = np.ravel_multi_index(parents.T, (256,)*3)
selected = np.isin(np.ravel_multi_index((xyz2[:, 0]//64).T, (256,)*3), codes)
assert selected.sum() == 50*8**3
expanded["bands"]["source"] = new["report"](selected)
print(json.dumps(dict(level=14, unit="m s^-2", domain_shifts=offsets.tolist(),
                      expanded=expanded, overlap={k:compare(v) for k,v in regions.items()}),
                 indent=2, allow_nan=False))
