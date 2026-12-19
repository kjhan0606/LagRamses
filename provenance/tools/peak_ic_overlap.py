"""Compare density and peculiar velocity convergence in co-located comoving blocks."""
import json
from pathlib import Path

import numpy as np
from qumond_peak_zoom_registration import cube


def load(model, lev):
    root = Path(model) / f"ic{lev}"
    n = 2**(lev-8)
    mask, h = cube(root / "ic_refmap")
    dx = h[3]
    np.testing.assert_allclose([dx, h[7], h[8], h[10], h[11]],
                               [100/(.6736*2**lev), .01, .0493017 if model == "q" else .315, 67.36, .0493017], rtol=2e-6)
    origin = np.array(h[4:7])/dx
    np.testing.assert_allclose(origin, np.rint(origin), atol=.002, rtol=0)
    centre = 128*n+n//2-np.rint(origin).astype(int)
    assert np.all(centre > n) and np.all(centre+n < mask.T.shape)
    window = tuple(slice(i-n-1, i+n+1) for i in centre)
    assert np.all(mask.T[window] == 1)
    del mask

    def crop(field):
        data, header = cube(root / field)
        assert header == h
        return data.T[window].astype(float)

    d = crop("ic_deltab")[1:-1, 1:-1, 1:-1]
    assert d.min() > -1
    c = np.zeros_like(d)
    for i, axis in enumerate("xyz"):
        v = crop("ic_velb"+axis)
        c -= np.gradient(v, dx, axis=i)[1:-1, 1:-1, 1:-1]
    return {"contrast": d, "convergence": c}


def average(a, count):
    w = len(a)//count
    assert w >= 2 and w*count == len(a)
    return a.reshape(count,w,count,w,count,w).mean((1,3,5)).ravel()


def compare(a, b):
    size = len(a)
    k = round(size*.1)
    def top(x):
        order = x.argsort()
        assert x[order[-k]] > x[order[-k-1]]
        return order[-k:]
    overlap = len(np.intersect1d(top(a), top(b)))
    return dict(k=k, shared=overlap, fraction=overlap/k, pearson=np.corrcoef(a,b)[0,1],
                rms_ratio=np.std(a)/np.std(b), same_sign=np.mean(np.sign(a)==np.sign(b)))


test = np.arange(100.)
assert compare(test, test)["shared"] == 10 and compare(test, -test)["shared"] == 0
fields = {(m,lev):load(m,lev) for m in "ql" for lev in (13,14)}
rows = []
for count in (32,16,8,4):
    for field in ("contrast","convergence"):
        data = {key:average(value[field],count) for key,value in fields.items()}
        row = dict(field=field, blocks=count**3, comoving_kpc_h=2*100000/256/count)
        for label, x, y in (("L14","q14","l14"), ("L13","q13","l13"),
                            ("q_resolution","q14","q13"), ("l_resolution","l14","l13")):
            row[label] = compare(data[x[0],int(x[1:])],data[y[0],int(y[1:])])
        # Remove a different constant and linear trend from each field.
        coord = np.indices((count,)*3).reshape(3,-1).T
        design = np.column_stack((np.ones(len(coord)),coord-(count-1)/2))
        basis = np.linalg.qr(design, mode="reduced")[0]
        residual = {}
        row["variance_after_affine"] = {}
        for (model,lev), values in data.items():
            centered = values-values.mean()
            clean = centered-basis@(basis.T@centered)
            assert np.max(abs(basis.T@clean)) < 1e-10*np.linalg.norm(centered)
            row["variance_after_affine"][f"{model}{lev}"] = np.var(clean)/np.var(centered)
            residual[model,lev] = clean
        for lev in (13,14):
            row[f"residual_L{lev}"] = compare(residual["q",lev],residual["l",lev])
        rows.append(row)
print(json.dumps(rows,indent=2,allow_nan=False))
