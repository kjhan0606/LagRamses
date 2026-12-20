"""Separate the uniform Newtonian field from the rest of the outer baryonic source."""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from environment import radial, regression, source
from native import A0, G, SI, assign, field_at, frame, poisson, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


regression()
n, dx = 512, .5
census = {(t["species"], float(t["radius"])): (int(t["count"]), float(t["mass"]))
          for t in read("masses")}
ref = {(float(t["cut"]), float(t["radius"])): t for t in read("forces")
       if int(t["n"]) == n and float(t["box"]) == n*dx}
with np.load("shell.npz", allow_pickle=False) as z, np.load("m11b_native.npz", allow_pickle=False) as main:
    core, shell = [], []
    for k in ["gas", "star"]:
        core.append(main[k][:, :4])
        shell.append(z[k])
        for cut, parts in [(20., core[-1]), (114., np.vstack([core[-1], shell[-1]]))]:
            number, mass = census[k, cut]
            assert len(parts) == number
            np.testing.assert_allclose(parts[:, 3].sum(), mass, rtol=1.e-10)
    axis = frame(main["gas"], 10.)
e1 = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
e2 = np.cross(axis, e1)
angles = np.arange(256)*(2*np.pi/256)
rays = np.cos(angles[:, None])*e1+np.sin(angles[:, None])*e2
radii = [7.75, 8.25, 9.75, 10.25]
points = (np.array(radii)[:, None, None]*rays).reshape(-1, 3)
pos = np.vstack(shell)
dist = np.linalg.norm(pos[:, :3], axis=1)
assert dist.min() > 20 and dist.max() <= 114
# Direct Newtonian monopole forces from all exterior particles at the origin,
# without periodic images. Sum of norms provides a triangle-inequality bound.
direct = G*(pos[:, 3]/dist**3)@pos[:, :3]
upper = G*np.sum(pos[:, 3]/dist**2)
assert np.linalg.norm(direct) <= upper
envelope = poisson(assign(shell, n, dx), dx, .25)
centre = field_at(envelope, dx, np.zeros((1, 3)))[0]
local = field_at(envelope, dx, points).reshape(len(radii), -1, 3)
field = []
for i, r in enumerate(radii):
    delta = local[i]-centre
    field.append(dict(radius=r, direct=np.linalg.norm(direct)/A0, coherent_bound=upper/A0,
                      periodic=np.linalg.norm(centre)/A0, normal=centre@axis/A0,
                      x=centre@e1/A0, y=centre@e2/A0, rms_variation=np.sqrt((delta**2).sum(axis=1).mean())/A0,
                      max_variation=np.linalg.norm(delta, axis=1).max()/A0))
write("field", field)
inner = poisson(assign(core, n, dx), dx, .25)
profiles, contrasts = [], []
for mode, potential, ext in (("inner", inner, np.zeros(3)), ("uniform", inner, centre),
                             ("resolved", inner+envelope, np.zeros(3))):
    q = potential+poisson(source(potential, dx, ext), dx)
    def avg(phi):
        return SI*radial(field_at(phi, dx, points).reshape(len(radii), -1, 3), rays)
    bar, Q = avg(potential), avg(q)
    assert min(bar) > 0 and min(Q) > 0
    if mode != "uniform":
        for k, value in [("bar", bar), ("Q", Q)]:
            np.testing.assert_allclose(value, [float(ref[114 if mode=="resolved" else 20, r][k])
                                               for r in radii], rtol=1.e-8, atol=0.)
    for i, r in enumerate(radii):
        profiles.append(dict(mode=mode, radius=r, bar=bar[i], Q=Q[i]))
    for i, j in [(0, 2), (0, 3), (1, 3)]:
        contrasts.append(dict(mode=mode, a=radii[i], b=radii[j], bar=np.log10(bar[j]/bar[i]),
                              Q=np.log10(Q[j]/Q[i])))
    print(mode, flush=True)
    del q
write("profiles", profiles)
write("contrasts", contrasts)
print("SHELL_FIELD_VERIFIED")
