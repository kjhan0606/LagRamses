"""Measure gas accumulation over a matched interval, including a force-law control."""
import json
import sys
from pathlib import Path

import numpy as np

from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap

mask, geom = refmap(Path("qmask"))
other, grid = refmap(Path("lmask"))
np.testing.assert_array_equal(mask, other)
np.testing.assert_array_equal(geom, grid)
assert N == 256 and mask.sum() == 15116
coords = np.argwhere(mask)
initial = np.loadtxt("initial.tsv")
offsets = np.indices((8,)*3).reshape(3, -1).T * 32
np.testing.assert_array_equal(initial[:, :3], offsets)
assert np.isfinite(initial).all()


def measure(paths):
    masses, headers = [], []
    for path in paths:
        contrast, h = snapshot_density(path)
        mass = (1 + contrast) * (h["gas_mass_code"] / N**3)
        assert np.isfinite(mass).all() and mass.min() > 0
        masses.append(mass)
        headers.append(h)
    for key in headers[0]:
        if key != "aexp":
            np.testing.assert_allclose(headers[0][key], headers[1][key], rtol=1e-9, atol=0)
    a, b = masses
    rows = []
    for i, shift in enumerate(offsets):
        ix = tuple(((coords + shift) % N).T)
        assert mask[ix].sum() == initial[i, 3]
        rows.append((b[ix] - a[ix]).sum() / a[ix].sum())
    ix = mask.astype(bool)
    start, end = a[ix].sum(), b[ix].sum()
    np.testing.assert_allclose(rows[0], end/start - 1, atol=1e-15, rtol=1e-10)
    return np.array(rows), (b[ix]-a[ix])/a[ix], dict(headers=headers,
        start_code=start, end_code=end, growth=rows[0], gaining=int((b[ix]>a[ix]).sum()))


def compare(x, y):
    return dict(correlation=np.corrcoef(x, y)[0, 1], opposite=int((x*y < 0).sum()),
                first_negative_second_positive=int(((x < 0) & (y > 0)).sum()))


late = sys.argv[1] == "late"
assert sys.argv[1] in ("early", "late")
models = ("Q", "L") if late else ("Q", "N", "L")
pairs = ("QL",) if late else ("QN", "QL", "NL")
epochs = (.01046884562391525, .011511148041795236, .01501900754072518)
assert len(sys.argv) == 2 + 2*len(models)
growth, cells, info = {}, {}, {}
for i, name in enumerate(models):
    growth[name], cells[name], info[name] = measure(sys.argv[2+2*i:4+2*i])
    for h, q, epoch in zip(info[name]["headers"], info["Q"]["headers"],
                           epochs[int(late):int(late)+2], strict=True):
        np.testing.assert_allclose(h["aexp"], epoch, rtol=1e-10, atol=0)
        for key in ("boxlen_ini", "h0", "omega_b"):
            np.testing.assert_allclose(h[key], q[key], rtol=2e-6, atol=0)
        if name == "L":
            assert h["omega_m"] > 2*h["omega_b"]
        else:
            np.testing.assert_allclose(h["omega_m"], h["omega_b"], rtol=1e-6, atol=0)
if late:
    # Independent momentum projection, archived for every translation.
    np.testing.assert_allclose(growth["Q"], initial[:, 4], rtol=1e-8, atol=1e-13)
else:
    growth["Q_minus_N"] = growth["Q"] - growth["N"]
for j, key in enumerate(("start_code", "end_code")):
    thermal = json.loads(Path(f"thermal{j}.json").read_text())
    for model, arm in (("Q", "QUMOND"), ("L", "LCDM")):
        direct = thermal[arm]["regions"]["initial_zoom_mask"]["gas_mass_code"]
        np.testing.assert_allclose(info[model][key], direct, rtol=1e-10, atol=0)
growth["Q_minus_L"] = growth["Q"] - growth["L"]
report = dict(models=info, cells={x+y:compare(cells[x], cells[y]) for x,y in pairs})
for label, select in (("translated", np.arange(512)>0), ("disjoint", initial[:,3]==0)):
    v = {k:a[select] for k,a in growth.items()}
    report[label] = dict(count=int(select.sum()),
        distribution={k:dict(target=growth[k][0], lower=int((x<growth[k][0]).sum()),
                        positive=int((x>0).sum()), quantiles=np.quantile(x,[.05,.5,.95]).tolist())
                      for k,x in v.items()},
        pairs={x+y:compare(v[x],v[y]) for x,y in pairs},
        initial_rate_vs_growth={k:compare(initial[select,col],v[k]) for k,col in zip(models,(7,11) if late else (7,7,11), strict=True)})
np.savetxt("growth.tsv", np.column_stack([initial[:,:4],initial[:,7],initial[:,11],*growth.values()]),
           header="dx dy dz overlap QN_rate99 L_rate99 " + " ".join(growth), delimiter="\t")
print(json.dumps(report, indent=2, allow_nan=False))
