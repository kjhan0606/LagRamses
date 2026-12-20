"""Test m11b pair membership and acceleration signs against independent mass normalizations."""
import csv
from itertools import product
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
    gs, gg = inward(stellar), inward(gaseous)
    dm_force = inward(poisson(assign([dm], n, dx), dx, .25))
    ref = [r for r in old if int(r["n"]) == n]
    np.testing.assert_array_equal([float(t["radius"]) for t in ref], nodes[1:])
    parts.append(np.stack([gs, gg, dm_force]))
    for fs, fg in cases:
        # Linear superposition applies to the Newtonian potential only.
        base = fs*stellar+fg*gaseous
        bar = fs*gs+fg*gg
        np.testing.assert_allclose(bar, inward(base), atol=1.e-22, rtol=1.e-9)
        q = inward(base+poisson(phantom(base, dx), dx))
        total = bar+dm_force
        result = np.stack([bar, total, q])
        assert result.min() > 0 and np.isfinite(result).all()
        if (fs, fg) == (1., 1.):
            for r, name in zip(result, ("bar", "total", "Q")):
                np.testing.assert_allclose(r, [float(t[name]) for t in ref], rtol=1.e-8, atol=1.e-23)
        archive[fs, fg, n] = result
        for j, radius in enumerate(nodes[1:]):
            profiles.append(dict(n=n, length=length, fs=fs, fg=fg, radius=radius, star=gs[j],
                                 gas=gg[j], dark=dm_force[j], bar=bar[j], total=total[j], Q=q[j]))
        print(n, fs, fg, flush=True)


def interval(coef):
    # Solve (s_a t + g_a)>0 and 10^-tol <= (s_b t + g_b)/(s_a t + g_a) <= 10^tol
    # on every mesh, using t=fs/fg. A zero lower bound denotes the positive limit.
    low, high = 0., np.inf
    for sa, ga, sb, gb in coef:
        for slope, offset in ((sa, ga), (sb, gb), (sb-lower*sa, gb-lower*ga),
                              (upper*sa-sb, upper*ga-gb)):
            if slope > 0.:
                low = max(low, -offset/slope)
            elif slope < 0.:
                high = min(high, -offset/slope)
            elif offset < 0.:
                return np.inf, -np.inf
    return low, high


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
cases = list(product((1., .6, 1.4), (1., .8, 1.2)))
meshes = ((256, 64.), (384, 96.), (512, 64.))
archive, profiles, parts = {}, [], []
for grid in meshes:
    fields(grid)
write("profiles", profiles)

parts = np.stack(parts)
lower, upper = 10**(-.03), 10**.03
limits, matches, robust = [], [], []
for cand in candidates:
    a, b = float(cand["a"]), float(cand["b"])
    i, j = np.searchsorted(nodes, [a, b])-1
    co = np.column_stack((parts[:, :2, i], parts[:, :2, j]))
    lo, hi = interval(co)
    origin = float(cand["limit"]) <= .03
    assert origin == (lo <= 1. <= hi)
    limits.append(dict(a=a, b=b, baseline=int(origin), lo=lo, hi=hi, possible=int(lo <= hi)))
    for fs, fg in cases:
        profiles3 = np.stack([archive[fs, fg, n] for n, box in meshes])
        sample = profiles3[:, :, [i, j]]
        ratio = np.log10(sample[:, 0, 1]/sample[:, 0, 0])
        keep = np.max(abs(ratio)) <= .03
        assert keep == (lo <= fs/fg <= hi)
        res = np.max(abs(sample[0]/sample[2]-1))
        box = np.max(abs(sample[1]/sample[0]-1))
        valid = max(res, box) < .05 and min(float(checks[r]["neff"]) for r in (a, b)) >= 100
        tags = dict(fs=fs, fg=fg, a=a, b=b, baseline=int(origin), outer=int(a>7),
                    bar=ratio[2], bar_max=max(abs(ratio)), matched=int(keep), stable=int(valid))
        matches.append(tags)
        if not origin and not (keep and valid):
            continue
        r1, r2 = np.searchsorted(rings, [a, b])
        speed = np.sqrt(profiles3[:, 1:]*nodes[1:]/SI)
        projected = np.einsum("vij,gmj->gvim", response[:, [r1, r2], 1:], speed)
        assert np.min(projected) > 0
        d = 2*np.log10(projected[:, :, 1]/projected[:, :, 0])+np.log10(a/b)
        if origin and fs == fg == 1.:
            for grid, tag in enumerate(("mid_", "wide_", "")):
                truth = [[float(original[k, a, b][tag+s]) for s in ("total", "Q")] for k in directions]
                np.testing.assert_allclose(d[grid], truth, rtol=0., atol=1.e-8)
        robust.append(dict(**tags, total=np.median(d[2, primary, 0]), Q=np.median(d[2, primary, 1]),
                           max_total=d[:, :, 0].max(), min_Q=d[:, :, 1].min(),
                           reverse_count=np.sum((d[:, :, 0]<0)&(d[:, :, 1]>0)), tested=3*len(directions)))
write("limits", limits)
write("matches", matches)
write("robust", robust)
assert sum(t["baseline"] for t in robust) == 8*len(cases)
print("MASS_NORMALIZATION_VERIFIED")
