"""Prospective native m11q comparison, with an m11b regression on all three force grids."""
import csv
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write
from projection import maps
from regular import measure

host = Path("host.txt").read_text().strip()
assert host in ("mhd_m11a", "mhd_m11c", "mhd_m11v", "mhd_m11b")
with np.load(host+"_native.npz", allow_pickle=False) as f:
    gas, star, dm = [f[k] for k in ("gas", "star", "dm")]
check()
normal = frame(gas, 10.)
np.testing.assert_allclose(normal@normal, 1.)
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
theta = np.arange(256)*(2*np.pi/256)
rays = np.cos(theta[:, None])*e1+np.sin(theta[:, None])*e2
nodes = np.arange(1, 161)/8
rings = np.arange(.75, 10.5, .5)
index = np.searchsorted(nodes, rings)
np.testing.assert_array_equal(nodes[index], rings)
points = (nodes[:, None, None]*rays).reshape(-1, 3)
p = gas[:, :3]
height = p@normal
r = np.linalg.norm(p-height[:, None]*normal, axis=1)
weight = gas[:, 3]*gas[:, 7]


def solve(n, side):
    print("grid", n, side, flush=True)
    dx = side/n
    def inward(phi):
        g = field_at(phi, dx, points).reshape(len(nodes), len(theta), 3)
        return -(g*rays).sum(axis=2).mean(axis=1)*SI
    bar = poisson(assign([gas, star], n, dx), dx, .25)
    b = inward(bar)
    q = inward(bar+poisson(phantom(bar, dx), dx))
    t = inward(bar+poisson(assign([dm], n, dx), dx, .25))
    assert np.isfinite([b, t, q]).all()
    return np.array([b, t, q])


def table(name, columns, rows):
    with open(name+".csv", "x", newline="") as stream:
        writer = csv.DictWriter(stream, columns.split(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


meshes = ((512, 64), (256, 64), (384, 96))
forces = np.array([solve(*m) for m in meshes])
write("fields", [dict(n=n, length=side, R=rad, bar=arr[0], total=arr[1], Q=arr[2])
                 for (n, side), field in zip(meshes, forces) for rad, arr in zip(nodes, field.T)])
usable = np.zeros(len(rings), bool)
checks = []
for j, center in enumerate(rings):
    w = weight[(abs(height)<1.) & (r>=center-.25) & (r<center+.25) & (weight>0)]
    neff = w.sum()**2/(w@w) if len(w) else 0.
    fine, middle, wide = forces[:, :, index[j]]
    inward = np.min([fine, middle, wide]) > 0
    resolution = max(abs(middle/fine-1)) if inward else np.inf
    volume = max(abs(wide/middle-1)) if inward else np.inf
    usable[j] = inward and max(resolution, volume) < .05 and neff >= 100.
    checks.append(dict(radius=center, neff=neff, inward=int(inward), resolution=resolution,
                       volume=volume, eligible=int(usable[j])))
write("checks", checks)
choices, pairs = [], []
for i, j in combinations(np.where(usable)[0], 2):
    if rings[j]-rings[i] < 2.:
        continue
    delta = np.log10(forces[:, 0, index[j]]/forces[:, 0, index[i]])
    selected = np.max(abs(delta)) <= .03
    if selected:
        pairs.append((i, j))
    choices.append(dict(a=rings[i], b=rings[j], fine=delta[0], middle=delta[1], wide=delta[2],
                        selected=int(selected), outer=int(rings[i] > 7.)))
table("choices", "a b fine middle wide selected outer", choices)
print("eligible", usable.sum(), "pairs", len(pairs), flush=True)

angles = range(0, 360, 45)
inc, pixel = np.pi/3, .1
catalog, projected = [], {}
for angle in angles:
    for beam, *args in maps(gas, normal, np.deg2rad(angle), inc, pixel):
        if not beam:
            continue
        info, share, side, use, v, _ = measure(*args)
        projected[angle, beam] = (info, use, v*info["direction"])
        catalog.append(dict(angle=angle, beam=beam, **info))
write("velocity", catalog)
print("regular views", [sum(t["regular"] for t in catalog if t["beam"] == k) for k in (1, 2)], flush=True)

# No interpolation through nonpositive circular speeds.
if not (forces[:, 1:] > 0.).all():
    raise ValueError("Nonpositive circular acceleration on projection grid. Inspect fields.csv.")
curves = np.sqrt(forces[:, 1:]*nodes/SI)
if host == "m11b":
    with open("pilot.csv") as stream:
        prior = {(int(t["angle"]), float(t["beam"]), float(t["radius"])): t for t in csv.DictReader(stream)
                 if t["halo"] == host and float(t["pixel"]) == pixel}
    assert len(pairs) == 8


def model(angle):
    pa = np.deg2rad(angle)
    X = np.cos(pa)*e1+np.sin(pa)*e2
    Y = np.cross(normal, X)
    u, v = p@X, p@Y
    rho = np.hypot(u, v)
    cos = np.sin(inc)*u/np.maximum(rho, 1.e-12)
    velocities = np.zeros_like(gas)
    velocities[:, :4] = gas[:, :4]
    velocities[:, 7] = gas[:, 7]
    # Replace only the velocities. A circular orbit projects as sin(i) cos(theta).
    results = {k: np.empty((3, 2, len(rings))) for k in (1, 2)}
    for g, fields in enumerate(curves):
        for k, curve in enumerate(fields):
            speed = np.interp(rho, np.r_[0., nodes], np.r_[0., curve])
            velocities[:, 4:7] = (speed/np.maximum(rho, 1.e-12))[:, None]*(u[:, None]*Y-v[:, None]*X)
            np.testing.assert_allclose(velocities[:, 4:7]@(np.sin(inc)*Y+np.cos(inc)*normal), speed*cos, atol=1.e-9)
            for beam, *args in maps(velocities, normal, pa, inc, pixel):
                if not beam:
                    continue
                _, _, _, use, fit, _ = measure(*args)
                np.testing.assert_array_equal(use, projected[angle, beam][1])
                results[beam][g, k] = fit
    return results


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


scores, diffs = [], []
models = {}
for angle in angles:
    for beam, pred in model(angle).items():
        models[angle, beam] = pred.copy()
        info, covered, data = projected[angle, beam]
        common = usable & covered
        if host == "m11b":
            for k, ring in enumerate(rings):
                row = prior[angle, beam, ring]
                assert int(row["regular"]) == info["regular"] and int(row["use"]) == common[k]
                expected = [float(row[key]) for key in ("fit", "total", "Q", "mid_total", "mid_Q", "wide_total", "wide_Q")]
                np.testing.assert_allclose(np.r_[data[k], pred[:, :, k].ravel()], expected, rtol=0, atol=1.e-7)
        tags = dict(angle=angle, beam=beam, regular=info["regular"])
        score = dict(**tags, count=int(common.sum()))
        for name, v in zip(("total", "Q"), pred[0]):
            score[name] = rms(data[common]-v[common]) if common.sum() >= 5 else ""
        records = []
        for i, j in pairs:
            vi, vo = [np.r_[data[t], pred[:, :, t].ravel()] for t in (i, j)]
            ok = common[i] and common[j] and min(vi.min(), vo.min()) > 0
            row = dict(**tags, a=rings[i], b=rings[j], outer=int(rings[i] > 7.),
                       supported=int(common[i] and common[j]), valid=int(ok))
            if ok:
                delta = 2*np.log10(vo/vi)+np.log10(rings[i]/rings[j])
                row.update(dict(zip(("gas", "total", "Q", "mid_L", "mid_Q", "wide_L", "wide_Q"), delta)))
                row["reversal"] = int(delta[0] < 0 and (delta[1::2] < 0).all() and (delta[2::2] > 0).all())
                records.append(row)
            diffs.append(row)
        for group in ("all", "outer"):
            chosen = [t for t in records if group == "all" or t["outer"]]
            score[group+"_n"] = len(chosen)
            score[group+"_sign"] = sum(t["reversal"] for t in chosen)
            for law in ("total", "Q"):
                score[group+"_"+law] = rms([t["gas"]-t[law] for t in chosen]) if chosen else ""
        scores.append(score)
write("scores", scores)
table("differences", "angle beam regular a b outer supported valid gas total Q mid_L mid_Q wide_L wide_Q reversal", diffs)
summary = dict(host=host, eligible=int(usable.sum()), pairs=len(pairs), outer_pairs=sum(int(rings[i]>7) for i,j in pairs))
for beam in (1, 2):
    group = [t for t in scores if t["beam"] == beam and t["regular"]]
    summary[str(beam)] = dict(regular=len(group), with_outer=sum(t["outer_n"]>0 for t in group),
                              outer_valid=sum(t["outer_n"] for t in group),
                              outer_reversal=sum(t["outer_sign"] for t in group))
Path("summary.json").write_text(json.dumps(summary, indent=2)+"\n")
print("M11B_REPRODUCED" if host == "m11b" else "FIRE_Q_COMPARISON_VERIFIED")
