"""Fit a common physical halo across both force grids and audit the bounds.

Exact rational checks refer to the archived decimal radius and speed
tables, never to a continuum limit of the underlying field solver.
"""
from fractions import Fraction as F
import json
from math import ceil, floor
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from rar_convex import main, convex_fit


def vector(values):
    return [F(str(x)) for x in values]


def kernel(r, a):
    # G M(<r)/r after radial integration of 3(1-r^2/a^2)_+.
    if r <= a:
        return r*r - 3*r**4/(5*a*a)
    return 2*a**3/(5*r)


def continuum(r, w):
    """Prove w.K(a) >= 0 with fractions, including possible interior minima."""
    # On each open interval w.K = A + B/a^2 + C*a^3. Below min(r)
    # the sign is constant. Above max(r) also check the limit at infinity.
    rw = sorted(set(r))
    assert sum(z*x*x for x, z in zip(r, w)) >= 0
    for i, a in enumerate(rw):
        assert sum(z*kernel(x, a) for x, z in zip(r, w)) >= 0
        if i+1 == len(rw):
            continue
        A = sum(z*x*x for x, z in zip(r, w) if x <= a)
        B = -F(3, 5)*sum(z*x**4 for x, z in zip(r, w) if x <= a)
        C = F(2, 5)*sum(z/x for x, z in zip(r, w) if x > a)
        if A < 0 and B > 0 and C > 0:
            # At a minimum with a^5=2B/(3C), value is A+5B/(3a^2).
            power = 2*B/(3*C)
            if a**5 < power < rw[i+1]**5:
                assert (5*B/3)**5 >= (-A)**5*power**2


def upper_sum(rows, w, k):
    assert all(q > k*s for r, q, s, b in rows)
    return sum(z*((q+(k if z >= 0 else -k)*s)**2-b)
               for (r, q, s, b), z in zip(rows, w))


def four_check(rows, report):
    """Reconstruct the shell test without using the stored coefficient array."""
    edges = vector(report["edges"])
    m = {r: (r, q, s, b) for r, q, s, b in rows}
    sub = [m[x] for x in edges if x != 0]
    k = F(str(report["k"]))
    def slack(u):
        mass = {F(0): F(0)}
        for i, r in enumerate(edges):
            if r:
                _, v, s, b = m[r]
                mass[r] = r*((v+(-1 if i % 2 == 0 else 1)*u*s)**2-b)
        x, y = [], []
        for a, b in zip(edges, edges[1:]):
            x.append(F(3, 5)*(b**5-a**5)/(b**3-a**3))
            y.append((mass[b]-mass[a])/(b**3-a**3))
        return (x[2]-x[1])*y[0]+(x[1]-x[0])*y[2]-(x[2]-x[0])*y[1]
    eps = F(1, 10**9)
    assert k > eps and all(v > (k+eps)*s for _, v, s, b in sub)
    assert slack(k-eps) < 0 < slack(k+eps)


def audit(rows, fit):
    r = [x[0] for x in rows]
    low = F(floor(1.e7*fit["lower"])-1, 10**7)
    high = F(ceil(1.e7*fit["upper"])+1, 10**7)
    assert 0 < low < high and high-low < F(1, 10**5)
    w = vector(fit["dual"])
    assert len(rows) == len(w)
    continuum(r, w)
    assert upper_sum(rows, w, low) < 0
    a, h = vector(fit["knots_kpc"]), vector(fit["weights"])
    assert len(a) == len(h) and min(a) > 0 and min(h) > 0
    for x, q, s, b in rows:
        speed2 = b + sum(y*kernel(x, t) for y, t in zip(h, a))
        assert 0 < q-high*s and (q-high*s)**2 <= speed2 <= (q+high*s)**2
    return [float(low), float(high)]


def run():
    if not __debug__:
        raise RuntimeError("Run the checks with assertions enabled")
    main()
    data = json.loads(Path("bounds.json").read_text())
    assert len(data) == 4
    records = []
    for ml in (.5, .7):
        grids = [g for g in data if g["ml"] == ml]
        a, b = grids
        assert a["radii"] == b["radii"] and a["sig"] == b["sig"]
        assert [g["cell_pc"] for g in grids] == [125., 62.5]
        cols = ("radii", "q", "sig", "b")
        by_grid = [list(zip(*(vector(g[c]) for c in cols))) for g in grids]
        individual = []
        for g, rows in zip(grids, by_grid):
            four_check(rows, g["four"])
            individual.append(audit(rows, g["convex"]))
        joint = convex_fit(*(np.array(a[c]+b[c]) for c in cols))
        bracket = audit(by_grid[0]+by_grid[1], joint)
        # At each radius, two intervals for V_h^2 must intersect. No
        # inter-ring constraint is imposed in this independent check.
        # sigma is common so the two k^2 terms cancel.
        floors = [abs(v*v-b0-q*q+b1)/(2*s*(v+q))
                  for (_, v, s, b0), (_, q, _, b1) in zip(*by_grid)]
        where = floors.index(max(floors))
        assert float(max(floors)) <= bracket[1] and max(x[0] for x in individual) <= bracket[1]
        ds = [float(np.linalg.norm((v-g["q"])/g["sig"]))
              for g, v in zip(grids, np.split(np.array(joint["speeds"]), 2))]
        chances = [float(ndtr(.5*d)) for d in ds]
        summary = dict(ml=ml, individual=individual, common=bracket,
                       independent_shell_floor=float(max(floors)), limiting_kpc=a["radii"][where],
                       distances=ds, conditional_accuracy=chances)
        print("CHECKED", summary, flush=True)
        records.append(dict(**summary, fit=joint))
    Path("common.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
