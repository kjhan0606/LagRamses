"""Do gravity measurements add information beyond the earlier gas state?"""
import json
from pathlib import Path

import numpy as np


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def predict(x, y, train, test):
    centre, scale = x[train].mean(axis=0), x[train].std(axis=0)
    assert np.all(scale > 0)
    mat = np.column_stack([np.ones(len(y)), (x-centre)/scale])
    coef, _, rank, singular = np.linalg.lstsq(mat[train], y[train], rcond=None)
    assert rank == mat.shape[1]
    return mat[test] @ coef, float(singular[0]/singular[-1])


def analyse(t, suffix, grid):
    xyz = np.column_stack([t[k] for k in ("dx", "dy", "dz")]).astype(int)//32
    np.testing.assert_array_equal(xyz, np.indices((8,)*3).reshape(3, -1).T)
    use = t["overlap"] == 0
    assert use.sum() == 509 and not use[0]
    def col(k):
        return t[k+suffix]
    y = col("Q_gain")-col("N_gain")
    gravity = col("Q_qumond")-col("N_newton")
    fixed = col("N_qumond")-col("N_newton")
    state = [col(f"{a}_{field}") for a in ("Q", "N") for field in ("delta", "flux")]
    models = dict(state=state, with_gravity=state+[gravity], with_fixed_N=state+[fixed])
    pred = {name:np.full(len(y), np.nan) for name in models}
    folds = []
    octant = (xyz//4) @ [4, 2, 1]
    for i in range(8):
        # Leave a guard of one lattice interval around the held-out octant,
        # including periodic images, and exclude every target-overlapping window.
        region = octant == i
        sep = np.abs(xyz[:, None, :]-xyz[region][None, :, :])
        gap = np.minimum(sep, 8-sep).max(axis=2).min(axis=1)
        train, test = use & (gap > 1), use & region
        assert not np.any(train & test) and train.sum() >= 293 and test.any()
        row = dict(octant=i, train=int(train.sum()), test=int(test.sum()))
        for label, columns in models.items():
            p, condition = predict(np.column_stack(columns), y, train, test)
            pred[label][test] = p
            row[label] = dict(rmse=rms(y[test]-p), condition=condition)
        folds.append(row)
    assert all(np.isfinite(p[use]).all() for p in pred.values())
    baseline = rms((y-pred["state"])[use])
    stats = {}
    for label, p in pred.items():
        error = rms((y-p)[use])
        stats[label] = dict(rmse=error, relative_to_state=error/baseline,
                            correct_sign=int((p[use]*y[use] > 0).sum()),
                            improved_folds=sum(row[label]["rmse"] < row["state"]["rmse"] for row in folds))
    table = np.column_stack([xyz[use]*32, octant[use], y[use], *(p[use] for p in pred.values())])
    np.savetxt(f"pred_{grid}{suffix}.tsv", table, delimiter="\t",
               header="dx dy dz octant difference "+" ".join(pred))
    return dict(rms_change_difference=rms(y[use]), metrics=stats, folds=folds)


idx = np.arange(20, dtype=float)
x = np.column_stack((idx, idx**2))
y = 1 + x @ [2., -3.]
p, _ = predict(x, y, idx < 15, idx >= 15)
np.testing.assert_allclose(p, y[-5:], rtol=1e-12)
out = {"scope":"Spatial interpolation in the same realization. The target and overlapping windows are excluded."}
for grid in (128, 256):
    table = np.genfromtxt(Path(f"windows_{grid}.tsv"), names=True)
    assert len(table) == 512 and np.isfinite(table.view(float)).all()
    out[grid] = {suffix or "all":analyse(table, suffix, grid) for suffix in ("", "_short")}
print(json.dumps(out, indent=2, allow_nan=False))
