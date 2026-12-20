"""Anchor a flexible spherical halo at the actual dark mass in several outer radii."""
import sys
import numpy as np
sys.path.insert(0, ".")
from halo import SI, cover, limits, linear_check, read, write

HOSTS = sorted({t['host'] for t in read('radii')})
assert len(HOSTS) == 8 and 'm11c' in HOSTS

G = 4.30091727003628e-6


def solve(r, bar, field, R, anchor, width, monotone=True):
    x = np.r_[r, R]**3

    def interval(err):
        low, high = limits(r, bar, field, err)
        return np.r_[low, anchor*10**(-width)], np.r_[high, anchor*10**width]

    def feasible(err):
        lo, hi = interval(err)
        return np.all(cover(x, lo, monotone) <= hi+1.e-9)

    lo, hi = 0., 2000.
    if feasible(0.):
        hi = 0.
    else:
        assert feasible(hi)
        for _ in range(46):
            mid = .5*(lo+hi)
            if feasible(mid):
                hi = mid
            else:
                lo = mid
    assert linear_check(x, *interval(hi+1.e-4), monotone)
    if hi > 1.e-4:
        assert not linear_check(x, *interval(hi-1.e-4), monotone)
    return hi


data = {}
for name in ("core", "m11q", "m11c", "m11v"):
    for row in read(name):
        h, r = row.get("halo", name), float(row.get("R", row.get("radius")))
        data[h, r, int(row["n"])] = np.array([float(row[k]) for k in ("bar", "total", "Q")])


mass = {(t["h"], float(t["r"])): float(t["dm"]) for t in read("mass")}
radii = read("radii")
ref = {(t["host"], t["model"], float(t["r"])): t for t in read("minimum")
       if t["mesh"] == "fine" and t["sample"] == "outer" and not int(t["double"])}
causes, thresholds = [], []
for h in HOSTS:
    r = np.array(sorted(float(t["r"]) for t in radii if t["host"] == h and t["eligible"] == "1" and float(t["r"]) > 7))
    bar, total, q = np.array([data[h, radius, 512] for radius in r]).T
    for model, field in (("Q", q), ("total", total)):
        for R in (11., 12., 14., 16., 18., 20.):
            gm = G*mass[h, R]
            target = np.sqrt(field*r/SI)
            vb2 = bar*r/SI
            for col, width in [("exact", 0.), ("e05", .05), ("e10", .10), ("e15", .15)]:
                record = ref[h, model, R]
                best = float(record[col])
                # Nonnegative halo: upper speed from enclosing all allowed mass.
                # Nonincreasing density: lower speed from a uniform sphere.
                vmax = np.sqrt(vb2+gm*10**width/r)
                vmin = np.sqrt(vb2+gm*10**(-width)*r**2/R**3)
                excess = np.maximum(0., target-vmax)
                deficit = np.maximum(0., vmin-target)
                direct = max(max(excess), max(deficit))
                assert direct <= best+1.e-6
                if R != 12.:
                    continue
                def test(rad, b, t, mono):
                    return solve(rad, b[None, :], t[None, :], np.array([R]), np.array([gm]), width, mono)
                unrestricted = test(r, bar, field, False)
                truncated = test(r[:-1], bar[:-1], field[:-1], True)
                assert max(unrestricted, truncated) <= best+1.e-6
                assert max(excess) <= unrestricted+1.e-6
                causes.append(dict(host=h, model=model, width=width, rings=len(r), last=r[-1],
                                   free=float(record["free"]), monotone=best, positive=unrestricted,
                                   truncated=truncated, exceeds_mass=max(excess), below_uniform=max(deficit),
                                   critical_r=r[np.argmax(np.maximum(excess, deficit))] if direct > 0 else ""))
            if R == 12.:
                # For a target speed tolerance u find the allowed M12 range.
                # Shell mass is affine in the shell densities. Optimize both ends.
                from scipy.optimize import linprog
                x = np.r_[r, R]**3
                mat = np.tril(np.ones((len(x), len(x))))*np.diff(np.r_[0., x])/x[-1]
                for u in (1., 3., 5.):
                    lo, hi = limits(r, bar[None, :], field[None, :], u)
                    A = np.vstack([mat[:-1], -mat[:-1], np.diff(np.eye(len(x)), axis=0)])
                    B = np.r_[hi/gm, -lo/gm, np.zeros(len(r))]
                    values = []
                    for sign in (1, -1):
                        lp = linprog(sign*mat[-1], A, B, method="highs",
                                     options={"primal_feasibility_tolerance": 1.e-9})
                        assert lp.success
                        values.append(sign*lp.fun)
                    lower, upper = values
                    assert 0 < lower <= upper
                    width = max(0., np.log10(lower), -np.log10(upper))
                    for col, w in [("exact", 0.), ("e05", .05), ("e10", .10), ("e15", .15)]:
                        assert (float(record[col]) <= u) == (w >= width)
                    thresholds.append(dict(host=h, model=model, kms=u, low=lower, high=upper, dex=width))
write("causes", causes)
write("limits", thresholds)
print("CAUSE_VERIFIED")
