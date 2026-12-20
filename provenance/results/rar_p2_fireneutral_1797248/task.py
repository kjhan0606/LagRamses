"""Test m11b pair membership and acceleration signs against neutral-fraction weighting at fixed mass or fixed profile."""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def key(r):
    return int(r["angle"]), float(r["beam"]), float(r["pixel"])


def fields(grid):
    n, length = grid
    dx = length/n
    print("mesh", n, length, flush=True)

    def inward(phi):
        value = field_at(phi, dx, points).reshape(len(nodes)-1, len(theta), 3)
        return -SI*(value*rays).sum(axis=2).mean(axis=1)

    stellar = poisson(assign([star], n, dx), dx, .25)
    gaseous = poisson(assign([gas], n, dx), dx, .25)
    proxy = poisson(assign([neutral], n, dx), dx, .25)
    gs, gg, gn = inward(stellar), inward(gaseous), inward(proxy)
    dm_force = inward(poisson(assign([dm], n, dx), dx, .25))
    ref = [r for r in old if int(r["n"]) == n]
    np.testing.assert_array_equal([float(t["radius"]) for t in ref], nodes[1:])
    for mode, (fs, fg, fn) in cases.items():
        # Linear superposition applies to the Newtonian potential only.
        base = fs*stellar+fg*gaseous+fn*proxy
        bar = fs*gs+fg*gg+fn*gn
        np.testing.assert_allclose(bar, inward(base), atol=1.e-22, rtol=1.e-9)
        q = inward(base+poisson(phantom(base, dx), dx))
        total = bar+dm_force
        result = np.stack([bar, total, q])
        assert result.min() > 0 and np.isfinite(result).all()
        if mode == "full":
            for r, name in zip(result, ("bar", "total", "Q")):
                np.testing.assert_allclose(r, [float(t[name]) for t in ref], rtol=1.e-8, atol=1.e-23)
        archive[mode, n] = result
        for j, radius in enumerate(nodes[1:]):
            profiles.append(dict(n=n, length=length, mode=mode, radius=radius, neutral=gn[j], star=gs[j],
                                 gas=gg[j], dark=dm_force[j], bar=bar[j], total=total[j], Q=q[j]))
        print(n, mode, flush=True)


check()
with np.load("m11b_native.npz", allow_pickle=False) as z:
    gas, star, dm = [z[k] for k in ("gas", "star", "dm")]
with np.load("response.npz", allow_pickle=False) as z:
    nodes, rings = z["nodes"], z["radii"]
    matrices = {key(t): m for t, m in zip(read("index"), z["matrices"], strict=True) if t["halo"] == "m11b"}
assert len(matrices) == 48
directions = list(matrices)
response = np.stack(list(matrices.values()))
primary = np.array([k[1:] == (1., .05) for k in directions])
assert primary.sum() == 8
old = [t for t in read("extended") if t["halo"] == "m11b"]
original = {(key(t), float(t["a"]), float(t["b"])): t for t in read("differences") if t["halo"] == "m11b"}
candidates = [t for t in read("candidates") if t["halo"] == "m11b"]
checks = {float(t["R"]): t for t in read("force_checks") if t["halo"] == "m11b"}
normal = frame(gas, 10.)
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(256)*2*np.pi/256
rays = np.cos(theta[:, None])*e1+np.sin(theta[:, None])*e2
points = (nodes[1:, None, None]*rays).reshape(-1, 3)
neutral = gas[:, :4].copy()
neutral[:, 3] *= gas[:, 7]
full_mass, proxy_mass = gas[:, 3].sum(), neutral[:, 3].sum()
norm = full_mass/proxy_mass
np.testing.assert_allclose([full_mass, proxy_mass], [801512354.1238512, 508752312.57388103], rtol=1.e-10)
cases = {"full": (1., 1., 0.), "neutral": (1., 0., 1.), "same_mass": (1., 0., norm),
         "same_shape": (1., 1./norm, 0.), "half_missing": (1., .5, .5),
         "neutral_hi_star": (1.4, 0., 1.), "neutral_lo_star": (.6, 0., 1.)}
write("mass", [dict(mode=m, star=fs, gas=fg, neutral=fn, gas_mass_Msun=fg*full_mass+fn*proxy_mass)
               for m, (fs, fg, fn) in cases.items()])
meshes = ((256, 64.), (384, 96.), (512, 64.))
archive, profiles = {}, []
for grid in meshes:
    fields(grid)
write("profiles", profiles)

matches, robust = [], []
for cand in candidates:
    a, b = float(cand["a"]), float(cand["b"])
    i, j = np.searchsorted(nodes, [a, b])-1
    origin = float(cand["limit"]) <= .03
    for mode in cases:
        profiles3 = np.stack([archive[mode, n] for n, box in meshes])
        sample = profiles3[:, :, [i, j]]
        ratio = np.log10(sample[:, 0, 1]/sample[:, 0, 0])
        keep = np.max(abs(ratio)) <= .03
        if mode == 'full':
            assert keep == origin
        res = np.max(abs(sample[0]/sample[2]-1))
        box = np.max(abs(sample[1]/sample[0]-1))
        valid = max(res, box) < .05 and min(float(checks[r]["neff"]) for r in (a, b)) >= 100
        tags = dict(mode=mode, a=a, b=b, baseline=int(origin), outer=int(a>7),
                    bar=ratio[2], bar_max=max(abs(ratio)), matched=int(keep), stable=int(valid))
        matches.append(tags)
        if not origin and not (keep and valid):
            continue
        r1, r2 = np.searchsorted(rings, [a, b])
        speed = np.sqrt(profiles3[:, 1:]*nodes[1:]/SI)
        projected = np.einsum("vij,gmj->gvim", response[:, [r1, r2], 1:], speed)
        assert np.min(projected) > 0
        d = 2*np.log10(projected[:, :, 1]/projected[:, :, 0])+np.log10(a/b)
        if origin and mode == 'full':
            for grid, tag in enumerate(("mid_", "wide_", "")):
                truth = [[float(original[k, a, b][tag+s]) for s in ("total", "Q")] for k in directions]
                np.testing.assert_allclose(d[grid], truth, rtol=0., atol=1.e-8)
        robust.append(dict(**tags, total=np.median(d[2, primary, 0]), Q=np.median(d[2, primary, 1]),
                           max_total=d[:, :, 0].max(), min_Q=d[:, :, 1].min(),
                           reverse_count=np.sum((d[:, :, 0]<0)&(d[:, :, 1]>0)), tested=3*len(directions)))
write("matches", matches)
write("robust", robust)
assert sum(t["baseline"] for t in robust) == 8*len(cases)
print("NEUTRAL_PROXY_VERIFIED")
