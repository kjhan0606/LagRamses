"""Measure paired speed changes and the difference from a fixed spherical halo."""
import csv
import json
import numpy as np
from scipy.interpolate import RegularGridInterpolator

ref = np.genfromtxt("reference.tsv", names=True)
r = ref["r"]
assert len(r) == 32 and np.all(np.diff(r)>0)
angle = 2*np.pi*np.arange(128)/128
unit = np.stack((np.cos(angle), np.sin(angle)), axis=1)
coords = r[:, None, None]*unit
box = 100000/.6736
idx = np.searchsorted(r, [1.77, 2.18, 2.57])
np.testing.assert_allclose(r[idx], [1.77, 2.18, 2.57])
f = np.log(r[idx[1]]/r[idx[0]])/np.log(r[idx[2]]/r[idx[0]])
weights = np.array([f-1, 1, -f])


def speeds(folder, level):
    a = np.loadtxt(f"{folder}/plane{level}.txt")
    x, y, z = [np.unique(a[:, i]) for i in range(3)]
    assert len(x)*len(y)*2 == len(a) == len(np.unique(a[:, :3], axis=0))
    np.testing.assert_allclose(z, [-.5/2**level, .5/2**level])
    for axis in x, y:
        np.testing.assert_allclose(np.diff(axis), 2.**-level)
    v = a[np.lexsort((a[:, 2], a[:, 1], a[:, 0])), 3:].reshape(len(x), len(y), 2, 2, 2)
    grad = RegularGridInterpolator((x*box, y*box), v.mean(axis=2))(coords)
    inward = np.einsum("raij,aj->rai", grad, unit)*1e8/box
    assert inward.min() > 0
    return np.sqrt(r*inward.mean(axis=1).T)


def response(n, q, nr, qr):
    vh2 = q*q-n*n
    # Only the isolated smooth reference is used to establish physical admissibility.
    assert min(vh2)>0
    fixed = np.sqrt(nr*nr+vh2)
    dq = qr-q
    df = fixed-q
    diff = qr-fixed
    def shape(v):
        return float(2*weights@np.log10(v[idx]/q[idx]))
    j, = np.flatnonzero(np.diff(np.sign(dq)))
    zero = r[j]-dq[j]*(r[j+1]-r[j])/(dq[j+1]-dq[j])
    row = dict(zero_kpc=zero, min_kpc=r[dq.argmin()], max_kpc=r[dq.argmax()],
               min_kms=dq.min(), max_kms=dq.max(), max_separation_kms=max(abs(diff)),
               shape_Q=shape(qr), shape_fixed=shape(fixed), shape_difference=shape(qr)-shape(fixed))
    return np.array([dq, df, diff]), row


halo = r*(ref["smooth_Q"]**2-ref["smooth_N"]**2)
assert min(np.diff(halo)) > 0
truth, metrics = response(*(ref[key] for key in ("smooth_N", "smooth_Q", "ring_N", "ring_Q")))
result = dict(isolated=metrics, max_quadrature_change_kms=max(ref["max_change_kms"]))
prior = np.genfromtxt("smooth/curves.tsv", delimiter="\t", names=True)
with open("response.tsv", "x") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow("level r dq df gap err_dq err_df err_gap".split())
    for level in (19, 20, 21):
        smooth = speeds("smooth", level)
        for field, speed in zip(("Newton_kms", "QUMOND_kms"), smooth, strict=True):
            np.testing.assert_allclose(speed[idx], prior[field][prior["level"] == level][-3:], rtol=1e-11)
        vals, row = response(*smooth, *speeds("ring", level))
        err = vals-truth
        row.update(max_abs_errors_kms=np.max(abs(err), axis=1).tolist(),
                   shape_difference_error=row["shape_difference"]-metrics["shape_difference"])
        result[str(level)] = row
        for radius, v, e in zip(r, vals.T, err.T, strict=True):
            writer.writerow([level, radius, *v, *e])
print(json.dumps(result, indent=2, allow_nan=False))
