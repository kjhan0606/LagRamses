"""Compare FIRE forces at matched gbar and bound spherical halo alternatives."""
import csv
import sys
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog

SI = 1.e6/3.0856775814913673e19
GRIDS = (512, 256, 384)
assert sys.argv[1:] in ([], ["m11c"])
EXTRA = ["m11q", "m11v"]+sys.argv[1:]
HOSTS = sorted(["m11i", "m11e", "m11b", "m11d", "m11h"]+EXTRA)


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cover(x, lower, monotone):
    # Least admissible cumulative mass. x is radius cubed, x[0] > 0.
    y = np.maximum.accumulate(np.maximum(0., lower))
    if not monotone:
        return y
    xx, yy = np.r_[0., x], np.r_[0., y]
    vertices = []
    for k in range(len(xx)):
        vertices.append(k)
        while len(vertices) > 2:
            a, b, c = vertices[-3:]
            if (yy[b]-yy[a])*(xx[c]-xx[b]) >= (yy[c]-yy[b])*(xx[b]-xx[a]):
                break
            vertices.pop(-2)
    return np.interp(x, xx[vertices], yy[vertices])


def limits(r, bar, total, eps):
    # In each grid M is R*(V_target^2 - V_bar^2) in units of G M.
    # For multiple meshes at one radius take the union's interval hull.
    v = np.sqrt(total*r/SI)
    vb2 = bar*r/SI
    lo = r*(np.maximum(v-eps, 0.)**2-vb2)
    hi = r*((v+eps)**2-vb2)
    return lo.min(axis=0), hi.max(axis=0)


def linear_check(x, low, high, monotone):
    # Independent feasibility test in shell densities.
    scale = max(np.max(abs(low)), np.max(abs(high)), 1.)
    m = np.tril(np.ones((len(x), len(x))))*np.diff(np.r_[0., x])/x[-1]
    A, b = [m, -m], [high/scale, -low/scale]
    if monotone:
        A.append(np.diff(np.eye(len(x)), axis=0))
        b.append(np.zeros(len(x)-1))
    ans = linprog(np.zeros(len(x)), np.vstack(A), np.concatenate(b), bounds=(0., None),
                  method="highs", options={"primal_feasibility_tolerance": 1.e-9})
    assert ans.status in (0, 2), ans.message
    return ans.success


def fit(r, bar, total, monotone):
    x = r**3
    def profile(e):
        low, high = limits(r, bar, total, e)
        mass = cover(x, low, monotone)
        return mass, np.max(mass-high)
    def exact(e):
        return linear_check(x, *limits(r, bar, total, e), monotone)

    if profile(0.)[1] <= 1.e-9:
        speed = 0.
    else:
        lo, hi = 0., 2000.
        assert profile(hi)[1] <= 0.
        for _ in range(47):
            mid = .5*(lo+hi)
            if profile(mid)[1] <= 0:
                hi = mid
            else:
                lo = mid
        speed = hi
    mass, violation = profile(speed)
    assert violation < 1.e-6
    rho = np.diff(np.r_[0., mass])/np.diff(np.r_[0., x])
    assert rho.min() >= -1.e-8
    if monotone:
        assert max(np.diff(rho)) < 1.e-7
    assert exact(speed+1.e-4)
    if speed > 1.e-4:
        assert not exact(speed-1.e-4)
    if len(total) == 1:
        actual = np.sqrt(bar[0]*r/SI+mass/r)
        error = abs(actual-np.sqrt(total[0]*r/SI))
        assert abs(max(error)-speed) < 1.e-7
    return speed, mass, rho


# Positive decreasing, hollow, and negative-mass controls.
toy = np.arange(1., 5.)
vbar = np.ones((1, 4))*SI*100
for m, signs in [([5, 26, 64, 101], (True, True)), ([1, 2, 30, 100], (True, False)),
                 ([10, 20, 15, 25], (False, False)), ([-1, 10, 15, 20], (False, False))]:
    for flag in (0, 1):
        val = fit(toy, vbar, vbar+np.array(m)*SI/toy**2, flag)[0]
        assert (val < 1.e-8) == signs[flag]
print("analytic shell controls passed")

data, points, radii = {}, {}, []
for label in ["core"]+EXTRA:
    for row in read(label):
        host, n = row.get("halo", label), int(row["n"])
        r = float(row.get("radius", row.get("R")))
        assert n in GRIDS and float(row["length"]) == (96. if n == 384 else 64.)
        assert (host, r, n) not in data
        data[host, r, n] = np.array([float(row[k]) for k in ("bar", "total", "Q")])
    for row in read(label+"_checks"):
        host = row.get("halo", label)
        r = float(row.get("R", row.get("radius")))
        force = np.array([data[host, r, n] for n in GRIDS])
        ok = force.min() > 0 and float(row["neff"]) >= 100
        ok = ok and np.max(abs(force[1]/force[0]-1)) < .05 and np.max(abs(force[2]/force[1]-1)) < .05
        assert int(ok) == int(row.get("keep", row.get("eligible")))
        if label == "core":
            np.testing.assert_allclose(force[0], [float(row[k]) for k in ("gbar", "gtotal", "gQ")], rtol=1.e-8, atol=0.)
        if ok:
            points[host, r] = force
        radii.append(dict(host=host, r=r, eligible=int(ok), neff=row["neff"], bar=force[0, 0],
                          total=force[0, 1], Q=force[0, 2]))
assert len(radii) == 20*len(HOSTS) and sorted(set(k[0] for k in points)) == HOSTS
write("radii", radii)

counts, pairs, bounds, shells = [], [], [], []
for sample in ["outer", "full", "fixed"]:
    selected = {h: sorted(r for host, r in points if host == h and
                          (sample == "full" or (sample == "outer" and r > 7.) or
                           (sample == "fixed" and r in (7.75, 8.25, 9.75, 10.25)))) for h in HOSTS}
    if sample != "fixed":
        for a, b in combinations(HOSTS, 2):
            block = []
            for i, j in product(selected[a], selected[b]):
                d = np.log10(points[b, j]/points[a, i])
                limit = max(abs(d[:, 0]))
                if limit > .03:
                    continue
                block.append(dict(sample=sample, first=a, second=b, r1=i, r2=j, worst=limit,
                                  bar=d[0, 0], total=d[0, 1], Q=d[0, 2],
                                  t_min=min(d[:, 1]), t_max=max(d[:, 1]), q_min=min(d[:, 2]), q_max=max(d[:, 2])))
            block.sort(key=lambda t: (t["worst"], t["r1"], t["r2"]))
            for rank, t in enumerate(block):
                pairs.append(dict(rank=rank+1, **t))
            counts.append(dict(sample=sample, first=a, second=b, trials=len(selected[a])*len(selected[b]), n=len(block)))
    for h, rr in selected.items():
        if len(rr) < 3 or (sample == "fixed" and len(rr) != 4):
            print("insufficient", sample, h, rr)
            continue
        r = np.array(rr)
        f = np.array([points[h, value] for value in rr]).transpose(1, 2, 0)
        for model, k in [("total", 1), ("Q", 2)]:
            for mesh, index in [("fine", [0]), ("middle", [1]), ("wide", [2]), ("range", [0, 1, 2])]:
                for flag in (0, 1):
                    speed, mass, density = fit(r, f[index, 0, :], f[index, k, :], flag)
                    tag = dict(sample=sample, host=h, model=model, mesh=mesh, decreasing=flag)
                    bounds.append(dict(**tag, rings=len(rr), first=r[0], last=r[-1], kms=speed))
                    if mesh in ("fine", "range"):
                        for rad, gm, rho in zip(rr, mass, density):
                            shells.append(dict(**tag, r=rad, GM=gm, slope=rho))
write("pairs", pairs)
write("counts", counts)
write("bounds", bounds)
write("shells", shells)
print("HALO_BOUNDS_VERIFIED")
