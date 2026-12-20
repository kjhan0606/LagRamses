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


