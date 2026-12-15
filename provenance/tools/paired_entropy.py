"""Test the adiabatic entropy inequality on disjoint gas leaves."""
import csv
import json
from pathlib import Path
import sys
from math import fsum
import numpy as np


def state(table):
    rho, u, vol = table.T
    if np.min(table) <= 0 or not np.isfinite(table).all():
        raise ValueError("Positive finite density, internal energy and volume required")
    m = rho * vol
    mass = fsum(m)
    return u**0.6 / rho, m / mass, mass, fsum(vol * u)


def ranked(x, weights):
    i = np.argsort(x, kind="stable")
    y, w = x[i], weights[i]
    p = np.r_[0., np.cumsum(w, dtype=np.longdouble).astype(float)]
    q = np.r_[0., np.cumsum(w * y, dtype=np.longdouble).astype(float)]
    np.testing.assert_allclose(p[-1], 1., atol=5e-15, rtol=0.)
    p[-1] = 1.
    if not np.all(np.diff(p) > 0.):
        raise ValueError("Indistinct mass boundaries")
    return y, p, q


def deficit(a, b):
    # For each possible cap, integrate min(x,cap) over mass.
    def capped(r, t):
        y, p, q = r
        j = np.searchsorted(y, t, side="right")
        return q[j] + t * (1. - p[j])

    r, s = ranked(*a), ranked(*b)
    t = np.unique(np.r_[0., r[0], s[0]])
    delta = capped(r, t) - capped(s, t)
    k = np.argmax(delta)
    # Independent extremum over mass coordinates of lower-tail integrals.
    p = np.union1d(r[1], s[1])
    gap = np.interp(p, r[1], r[2]) - np.interp(p, s[1], s[2])
    j = np.argmax(gap)
    direct = fsum(np.minimum(a[0], t[k]) * a[1]) - fsum(np.minimum(b[0], t[k]) * b[1])
    np.testing.assert_allclose([delta[k], gap[j]], direct, rtol=0, atol=2e-14)
    return dict(deficit=delta[k], cap=t[k], mass_coordinate=p[j],
                tail_deficit=gap[j], direct=direct)


def measure(start, stop):
    x, a, m0, u0 = state(start)
    y, b, m1, u1 = state(stop)
    np.testing.assert_allclose(m1, m0, rtol=2e-12, atol=0)
    ref = fsum(x*a)
    x, y = x/ref, y/ref
    out = deficit((x, a), (y, b))
    bad = y < x.min() * (1.-1e-10)
    rho, u, vol = stop.T
    low = (rho * ref * x.min())**(5./3.)
    out.update(dlogK=(fsum(b * np.log(y)) - fsum(a * np.log(x))) * (5./3.),
               dmean=fsum(y*b) - 1., mass_below=fsum(b[bad]), n_below=int(bad.sum()),
               minimum_K_ratio=(y.min()/x.min())**(5./3.),
               floor_U_over_U0=fsum(vol * np.maximum(low-u, 0.))/u0,
               U_over_U0=u1/u0, mass=m0, mass_drift=m1/m0 - 1.)
    return out


def checks():
    # An adiabatic exchange of equal masses, followed by full mixing.
    x = np.array([[1., 1., .5], [1., 2.**(5./3.), .5]])
    rho = np.array([2., 2./3.])
    y = np.column_stack((rho, (rho * np.array([2., 1.]))**(5./3.), .5/rho))
    assert abs(measure(x, y)["dlogK"]) < 1.e-14
    assert measure(x, y)["deficit"] < 1.e-14
    z = np.array([[1., y[:, 1] @ y[:, 2], 1.]])
    assert measure(x, z)["deficit"] < 1.e-14
    assert measure(x, z)["dlogK"] > 0
    hot = x.copy()
    hot[1, 1] *= 1.5
    assert measure(x, hot)["deficit"] < 1.e-14
    hot[0, 1] *= .8
    r = measure(x, hot)
    assert r["dlogK"] > 0 and r["mass_below"] == .5
    np.testing.assert_allclose(r["deficit"], (1.-.8**.6)/3., atol=5e-15, rtol=0)
    # No minimum violation, positive mean log K and a middle-tail deficit.
    shape = np.array([[1., 1., .25], [1., 2., .25], [1., 3., .5]])
    change = shape.copy()
    change[1, 1] = 1.5
    change[2, 1] = 4
    t = measure(shape, change)
    assert t["mass_below"] == 0 and t["dlogK"] > 0 and t["deficit"] > .01


def extract(file, n, steps):
    d = np.fromfile(file, "<f8").reshape(-1, 5)
    if len(d) != 2*(n**3 - (n//4)**3 + (n//2)**3):
        raise ValueError("Incorrect leaf count")
    ends = []
    for step in [0, steps]:
        leaves = []
        for m in [n, 2*n]:
            a = d[(d[:, 0] == step) & (d[:, 1] == m.bit_length()-1)]
            k = np.arange(m**3)
            middle = np.logical_and.reduce([((k//i)%m >= 3*m//8) &
                                            ((k//i)%m < 5*m//8) for i in [1, m, m*m]])
            a = a[np.argsort(a[:, 2])]
            np.testing.assert_array_equal(a[:, 2], k[middle if m>n else ~middle])
            leaves.append(a[:, 3:5])
        ends.append(np.vstack(leaves))
    return ends


def volumes(n):
    return np.r_[np.full(n**3 - (n//4)**3, n**-3.), np.full((n//2)**3, (2*n)**-3.)]


def zones(n):
    # One layer on each side of the fixed central refinement, including corners.
    lists = []
    for m in (n, 2*n):
        lo, hi = 3*m//8, 5*m//8
        k = np.arange(m**3)
        def box(i, j):
            return np.logical_and.reduce([((k//s)%m >= i) & ((k//s)%m < j) for s in (1, m, m*m)])
        inner = box(lo, hi)
        if m == n:
            lists.append(box(lo-1, hi+1)[~inner].astype(int))
        else:
            lists.append(2 + box(lo+1, hi-1)[inner].astype(int))
    return np.concatenate(lists)


def localize(start, stop, n):
    zone = zones(n)
    rho, u, vol = stop.T
    w = rho*vol
    w /= fsum(w)
    low = np.min(start[:, 1] / start[:, 0]**(5./3.))
    rel = u/rho**(5./3.)/low
    reject = rel < (1.-1.e-10)**(5./3.)
    stats = {}
    for i, key in enumerate(["base_bulk", "base_edge", "fine_edge", "fine_bulk"]):
        region = zone == i
        mass = fsum(w[region])
        stats[key+"_mass"] = mass
        stats[key+"_below"] = fsum(w[region & reject])
        stats[key+"_min"] = rel[region].min()
    np.testing.assert_allclose(sum(stats[k] for k in stats if k.endswith("_below")),
                               fsum(w[reject]), atol=1e-14, rtol=0.)
    return stats


def main():
    checks()
    ref = json.loads(Path("audit.json").read_text())
    if len(sys.argv) == 2 and sys.argv[1] == "extract":
        data = {}
        for n in (16, 32, 64):
            for key in ("zero", "unit"):
                start, stop = extract(f"{key}{n}.bin", n, 60)
                np.testing.assert_array_equal(data.setdefault(f"start{n}", start), start)
                data[f"{key}{n}"] = stop
        np.savez_compressed("endpoints.npz", **data)
    elif len(sys.argv) != 1:
        raise ValueError("Use extract to load original records")
    rows = []
    with np.load("endpoints.npz") as data:
        for n in (16, 32, 64):
            vol = volumes(n)
            assert fsum(vol) == 1.
            start = np.column_stack((data[f"start{n}"], vol))
            for key in ("zero", "unit"):
                r = ref[f"{n}_{key}"]
                assert r["steps"] == 60
                stop = np.column_stack((data[f"{key}{n}"], vol))
                stats = measure(start, stop)
                regions = localize(start, stop, n)
                np.testing.assert_allclose(sum(regions[k] for k in regions if k.endswith("_below")),
                                           stats["mass_below"], atol=1e-14, rtol=0.)
                stats.update(regions)
                kvals = start[:, 1] / start[:, 0]**(5./3.)
                np.testing.assert_allclose([kvals.min(), kvals.max()],
                                           [r["initial_K_min"], r["initial_K_max"]], rtol=3e-14, atol=0)
                np.testing.assert_allclose(stats["dlogK"], r["delta_mass_weighted_lnK"],
                                           rtol=0, atol=2e-13)
                rows.append(dict(N=n, beta=int(key=="unit"), z=1/r["a_end"]-1, **stats))
                print(n, key, " ".join(f"{k}={stats[k]:.8g}" for k in
                      ("dlogK", "deficit", "mass_below", "minimum_K_ratio", "U_over_U0")))
    with open("entropy.csv", "x", newline="") as f:
        out = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print("Checked six runs, leaf mass and volume, caps and lower tails.")


if __name__ == "__main__":
    main()
