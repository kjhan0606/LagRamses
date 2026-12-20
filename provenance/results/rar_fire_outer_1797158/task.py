"""Separate mass aperture, periodic box, mesh and QUMOND vector-field effects for m11b."""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from native import A0, SI, assign, check, field_at, frame, phantom, poisson, unit, write


def enhancement(g):
    return .5 + np.sqrt(.25 + A0 / np.maximum(g, A0 * 1.e-30))


def solve(n, length, cut):
    print("mesh, box, aperture", n, length, cut, flush=True)
    dx = length/n
    assert n % 8 == 0 and length/2 > cut + dx

    def source(name):
        ext = outer[name]
        use = dist[name] <= cut
        material = np.concatenate([core[name][:, :4], ext[use]])
        count, mass = census[name, cut]
        assert len(material) == count
        np.testing.assert_allclose(material[:, 3].sum(), mass, rtol=1.e-10)
        return material

    def sample(phi):
        return field_at(phi, dx, points).reshape(len(radius), len(theta), 3)

    def inward(vectors):
        return -(vectors * rays).sum(axis=2).mean(axis=1)

    bar = poisson(assign([source("gas"), source("star")], n, dx), dx, .25)
    g = sample(bar)
    b = inward(g)
    assert b.min() > 0
    # Two diagnostic interpolations, evaluated only for comparison.
    scalar = enhancement(b)*b
    vector = inward(enhancement(np.linalg.norm(g, axis=2))[:, :, None]*g)
    q = inward(sample(bar + poisson(phantom(bar, dx), dx)))
    total = inward(sample(bar + poisson(assign([source("dm")], n, dx), dx, .25)))
    quantities = dict(bar=b, scalar=scalar, vector=vector, Q=q, total=total)
    for k, val in quantities.items():
        assert np.isfinite(val).all(), k
    if (n, length, cut) == (384, 96, 20):
        for k in ("bar", "Q", "total"):
            np.testing.assert_allclose(quantities[k]*SI, [float(r[k]) for r in old], rtol=1.e-9, atol=1.e-24)
    for j, r in enumerate(radius):
        rows.append(dict(n=n, box=length, dx=dx, cut=cut, radius=r,
                         **{k: val[j]*SI for k, val in quantities.items()}))
    print("minimum radial fields", *(v.min()*SI for v in quantities.values()), flush=True)


with open("masses.csv") as f:
    census = {(r["species"], float(r["radius"])): (int(r["count"]), float(r["mass"]))
              for r in csv.DictReader(f)}
with open("extended.csv") as f:
    old = [r for r in csv.DictReader(f) if r["halo"] == "m11b" and int(r["n"]) == 384]
with np.load("m11b_native.npz", allow_pickle=False) as f:
    core = {k: f[k] for k in f}
with np.load("shell.npz", allow_pickle=False) as f:
    outer = {k: f[k] for k in f}
dist = {k: np.linalg.norm(v[:, :3], axis=1) for k, v in outer.items()}
assert all(r.min() > 20 and r.max() <= 114 for r in dist.values())
normal = frame(core["gas"], 10.)
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(256)*(2*np.pi/256)
rays = np.cos(theta[:, None])*e1 + np.sin(theta[:, None])*e2
radius = np.arange(1, 161)/8
points = (radius[:, None, None]*rays).reshape(-1, 3)
np.testing.assert_array_equal(radius, [float(r["radius"]) for r in old])
cases = {
    "inner": [(384, 96, 20)] + [(512, 128, cut) for cut in (20, 30, 40, 50)],
    "halo": [(512, 256, cut) for cut in (20, 50, 80, 114)] + [(640, 320, 114)],
    "refine": [(640, 256, cut) for cut in (20, 114)],
}
check()
rows = []
for case in cases[sys.argv[1]]:
    solve(*case)
write("forces", rows)
print("FIRE_OUTER_VERIFIED")
