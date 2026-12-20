"""Anchor a flexible spherical halo at the actual dark mass in the 20 kpc aperture."""
import json
import sys
import numpy as np
sys.path.insert(0, ".")
from halo import GRIDS, cover, limits, linear_check, read, write

HOSTS = sorted({t['host'] for t in read('radii')})
assert len(HOSTS) == 8 and 'm11c' in HOSTS

G = 4.30091727003628e-6


def solve(r, bar, field, anchor, width, monotone):
    x = np.r_[r, 20.]**3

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
constraints = []
for h in HOSTS:
    with open(h+".json") as f:
        audit = json.load(f)
    assert audit.get("host", audit.get("run", "").split("_")[0]) == h
    gm = G*audit["dm"]["mass_Msun"]
    assert gm > 0
    for t in read("bounds"):
        if t["host"] != h or t["mesh"] not in ("fine", "range"):
            continue
        smp = t["sample"]
        rings = sorted(float(row["r"]) for row in read("radii") if row["eligible"] == "1" and row["host"] == h)
        if smp == "outer":
            rings = [r for r in rings if r > 7.]
        elif smp == "fixed":
            rings = [r for r in rings if r in (7.75, 8.25, 9.75, 10.25)]
        assert len(rings) == int(t["rings"])
        grids = GRIDS if t["mesh"] == "range" else GRIDS[:1]
        f = np.array([[data[h, r, n] for r in rings] for n in grids])
        target = f[:, :, 1 if t["model"] == "total" else 2]
        base = float(t["kms"])
        vals = [solve(np.array(rings), f[:, :, 0], target, gm, w, int(t["decreasing"])) for w in (0., .15, .30)]
        assert max(np.diff(vals+[base])) < 1.e-6
        constraints.append(dict(**t, mass=gm/G, exact=vals[0], dex15=vals[1], dex30=vals[2]))
assert len(constraints) == sum(t['mesh'] in ('range', 'fine') for t in read('bounds'))
write("constraints", constraints)

# In every view the regularity cut was fixed before comparing the models.
views = read("oldviews")
pairs = [t for t in read("pairs") if t["sample"] == "outer"]
edges = {(t["first"], t["second"]) for t in pairs}
regular = []
for beam in (1, 2):
    valid = {}
    for h in HOSTS:
        if h in ("m11q", "m11c", "m11v"):
            rows = [r for r in read(h+"_views") if float(r["beam"]) == beam]
        else:
            rows = [r for r in views if r["halo"] == h and float(r["pixel"]) == .1 and float(r["beam"]) == beam]
        assert len(rows) == 8
        valid[h] = sum(int(t["regular"]) for t in rows)
    for a, b in sorted(edges):
        regular.append(dict(beam=beam, a=a, b=b, views_a=valid[a], views_b=valid[b], combinations=valid[a]*valid[b]))
write("regular", regular)

# Estimate a single offset from the inner rings alone. No outer ring
# enters this normalization. Weight each pair of galaxies equally.
holdout = []
resid = read("residuals")
for grid in GRIDS:
    for model in ("total", "Q"):
        d = {(t["host"], float(t["r"])): float(t[model]) for t in resid
             if t["sample"] == "full" and int(t["grid"]) == grid}
        for cut in (5.25, 6.25):
            inner = {}
            for h in HOSTS:
                values = [x for (s,r),x in d.items() if s == h and r <= cut]
                assert len(values) >= 5
                inner[h] = np.mean(values)
            for removed in ("none", "mhd", *HOSTS):
                for sel in ("all", "best"):
                    raw, calibrated = [], []
                    for a, b in sorted(edges):
                        if removed in (a,b) or (removed == "mhd" and {a,b} & {"m11c", "m11v"}):
                            continue
                        rows = [t for t in pairs if (t["first"],t["second"]) == (a,b) and
                                (sel == "all" or t["rank"] == "1")]
                        y = np.array([d[b, float(t["r2"])]-d[a, float(t["r1"])] for t in rows])
                        raw.append(np.mean(y*y))
                        calibrated.append(np.mean((y-(inner[b]-inner[a]))**2))
                    holdout.append(dict(grid=grid, model=model, cut=cut, removed=removed, selection=sel,
                                        pairs=len(raw), raw=np.sqrt(np.mean(raw)), held=np.sqrt(np.mean(calibrated))))
match = {(int(t["grid"]), t["model"], t["removed"], t["selection"]): t for t in read("matched") if t["sample"] == "outer"}
for t in holdout:
    prior = match[t["grid"], t["model"], t["removed"], t["selection"]]
    assert abs(t["raw"]-float(prior["rms"])) < 1.e-12 and t["held"]+1.e-12 >= float(prior["free"])
write("holdout", holdout)
print("ANCHOR_VERIFIED")
