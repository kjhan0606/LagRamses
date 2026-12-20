"""Sample the entire 20 kpc aperture before projecting a beam onto the fitted rings."""
import csv
import sys

import numpy as np
sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def solve(label, n, length):
    print(label, n, length, flush=True)
    with np.load(label + "_native.npz", allow_pickle=False) as f:
        gas, star, dm = [f[k] for k in ("gas", "star", "dm")]
    normal = frame(gas, 10.)
    e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    e2 = np.cross(normal, e1)
    theta = np.arange(256) * (2 * np.pi / 256)
    rays = np.cos(theta[:, None]) * e1 + np.sin(theta[:, None]) * e2
    radius = np.arange(1, 161) / 8
    points = (radius[:, None, None] * rays).reshape(-1, 3)
    dx = length / n

    def inward(phi):
        vectors = field_at(phi, dx, points).reshape(len(radius), len(theta), 3)
        return -(vectors * rays).sum(axis=2).mean(axis=1) * SI

    bar = poisson(assign([gas, star], n, dx), dx, .25)
    b = inward(bar)
    q = inward(bar + poisson(phantom(bar, dx), dx))
    t = inward(bar + poisson(assign([dm], n, dx), dx, .25))
    assert np.isfinite([b, t, q]).all()
    old = {(float(r["R_kpc"])): r for r in archive if r["halo"] == label
           and int(r["n"]) == n and float(r["L_kpc"]) == length and float(r["filter_kpc"]) == .25}
    assert len(old) == 20
    for j, r in enumerate(radius):
        if r in old:
            original = [float(old[r][k]) for k in ("g_bar", "g_total", "g_Q")]
            np.testing.assert_allclose([b[j], t[j], q[j]], original, rtol=1.e-9, atol=1.e-24)
        rows.append(dict(halo=label, n=n, length=length, radius=r, bar=b[j], total=t[j], Q=q[j]))
    print("Minimum inward total and Q", t.min(), q.min(), flush=True)


archive, rows = [], []
for filename in ("pilot.csv", "extra.csv"):
    with open(filename) as f:
        archive.extend(csv.DictReader(f))
check()
for name in ("m11b", "m11h", "m11d", "m11i", "m11e"):
    for grid, box in [(256, 64), (384, 96), (512, 64)]:
        solve(name, grid, box)
assert len(rows) == 2400
write("extended", rows)
print("FIRE_EXTENDED_VERIFIED")
