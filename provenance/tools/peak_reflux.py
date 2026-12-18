"""Stress test a single 2:1 interface with frozen input states and supplied fluxes."""
import json
from pathlib import Path
import subprocess

import numpy as np


def thermal(u):
    assert np.isfinite(u).all() and u[0] > 1.e-10
    return u[4] - .5*np.dot(u[1:4], u[1:4])/u[0]


def physical(u, d):
    velocity = u[d]/u[0]
    f = u*velocity
    p = (2/3)*thermal(u)
    f[d] += p
    f[4] += velocity*p
    return f


def kick(fields, dt):
    u = np.array(fields[:18], float)
    h = .5*dt*np.array(fields[18:21], float)
    u[4] += np.dot(h, u[1:4]) + .5*u[0]*np.dot(h, h)
    u[1:4] += h*u[0]
    assert thermal(u) > 0
    return u


def fixtures():
    # The first synthetic coarse cell is cold, while the ghost seen by
    # a naive fine-only scheme would have the same state as the hot cell.
    for tag in ("cold", "constant", "passive"):
        for d in (1, 2, 3):
            for s in (-1, 1):
                fine = np.zeros(18)
                fine[[0, 4]] = 1
                coarse = fine.copy()
                flux = physical(fine, d)
                if tag == "cold":
                    coarse[4] = .001
                    flux[4] = s*.4
                if tag == "passive":
                    fine[5:] = .01
                    flux[5:] = s*.01
                yield tag, d, s, .005, coarse, [(fine, flux)]*4
    # Reassign four distinct recorded fine states to a synthetic parent face.
    # This is not an extracted AMR stencil or an evolved subcycle.
    lines = Path("faces.txt").read_text().splitlines()
    for i in range(7):
        _, *params = lines[7*i].split()
        dt, dx = map(float, params[3:5])
        coarse = kick(params[5:], dt)
        for j in range(6):
            faces = []
            for m in range(4):
                _, axis, side, *row = lines[7*((i+m)%7)+j+1].split()
                faces.append((kick(row, dt), np.asarray(row[21:], float)*dx/dt))
            yield "reassigned", int(axis), int(side), dt/dx, coarse, faces


rows = []
groups = []
for tag, d, s, lc, coarse, faces in fixtures():
    for weights in ((1.,), (.5, .5), (.25, .75)):
        group = []
        for w in weights:
            for fine, flux in faces:
                lf = 2*w*lc
                group.append((len(rows), w, fine, flux))
                rows.append(np.r_[s, d, lc, lf, coarse, fine, lf*flux])
        groups.append((tag, d, s, lc, coarse, group))
np.savetxt("inputs.txt", rows, fmt=["%d", "%d"] + ["%.17e"]*56)
with open("inputs.txt") as source, open("outputs.txt", "w") as result:
    subprocess.run(["./replay"], stdin=source, stdout=result, check=True)
output = np.loadtxt("outputs.txt")
assert output.shape == (len(rows), 20) and np.isfinite(output).all()
counts = {}
worst = 0.
for tag, d, s, lc, coarse, group in groups:
    stats = counts.setdefault(tag, dict(groups=0, limited=0, negative_unlimited=0, min_thermal=1e30))
    stats["groups"] += 1
    coarse_increment = np.zeros(18)
    raw = coarse + s*lc*physical(coarse, d)
    directional = np.zeros(18)
    fine_fluxes = []
    for index, w, fine, flux in group:
        theta, cfl = output[index, :2]
        value = output[index, 2:]
        lf = 2*w*lc
        assert 0 <= theta <= 1 and 0 < cfl < 1
        stats["limited"] += int(theta < 1)
        if tag == "constant":
            assert theta == 1
            np.testing.assert_array_equal(value, lf*flux)
        cf = coarse + 6*s*lc*(physical(coarse, d)-value/lf)
        ff = fine + 6*s*(value-lf*physical(fine, d))
        for state in (cf, ff):
            assert thermal(state) > 0 and state[5:].min() >= 0
        directional += w*cf/4
        coarse_increment -= s*value/8
        fine_fluxes.append(s*value)
        raw -= s*lf*flux/8
    direct = coarse + s*lc*physical(coarse, d) + coarse_increment
    # Bound round-off using the magnitudes of the summands. At rest the
    # pressure fluxes cancel and the expected momentum itself is zero.
    scale = abs(coarse) + lc*abs(physical(coarse, d)) + np.sum(np.abs(fine_fluxes), axis=0)/8
    delta = abs(direct - (5*coarse+directional)/6)
    assert np.all(delta <= 32*np.finfo(float).eps*scale), (tag, delta, scale)
    assert thermal(direct) > 0 and direct[5:].min() >= 0
    stats["min_thermal"] = min(stats["min_thermal"], thermal(direct))
    stats["negative_unlimited"] += int(thermal(raw) < 0 or raw[5:].min() < 0)
    balance = 8*coarse_increment + np.sum(fine_fluxes[::-1], axis=0)
    scale = np.sum(np.abs(fine_fluxes), axis=0)
    worst = max(worst, float(np.max(abs(balance)/np.maximum(scale, 1e-300))))
assert worst < 2e-15
for tag in ("cold", "passive"):
    assert counts[tag]["negative_unlimited"] == counts[tag]["groups"]
assert counts["reassigned"]["limited"] > 0
print(json.dumps(dict(counts=counts, subfaces=len(rows), worst_relative_imbalance=worst), indent=2, allow_nan=False))
