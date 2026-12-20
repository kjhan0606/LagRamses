"""Distance from m11b among SPARC pairs matched to 0.03 dex at common mass parameters."""
import csv
from itertools import product
from pathlib import Path
from zipfile import ZipFile
import sys

import numpy as np
from scipy.optimize import linprog
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(key):
    with open(key+".csv") as f:
        return list(csv.DictReader(f))


bounds = [(.8, 1.2), (.3, .7), (.5, .9)]
vertices = np.array(list(product(*bounds)))
tol = 10**.03
hosts = {r["name"]: r for r in read("hosts") if r["subset"] == "outer"}
support = {r["name"]: r for r in read("support") if r["group"] == "outer"}
targets = {float(t["target_si"]) for t in support.values()}
target, = targets
assert len(hosts) == len(support) == 175
robust = {(t["name"], float(t["a"]), float(t["b"])) for t in read("robust")}


def lp(c, A, b, limits):
    result = linprog(c, A_ub=A, b_ub=b, bounds=limits, method="highs",
                     options={"primal_feasibility_tolerance": 1.e-9})
    assert result.status in (0, 2), result.message
    return result.x if result.status == 0 else None


def best(A):
    # The admissible positive pair lies between two rays of slope 10^(+/-0.03).
    # Minimize the larger acceleration and maximize the smaller one.
    wedges = np.array([A[0]-tol*A[1], A[1]-tol*A[0]])
    if np.any((wedges@vertices.T).min(axis=1) > 1.e-10):
        return None
    rows = np.column_stack([np.vstack([wedges, A]), [0, 0, -1, -1]])
    low = lp([0, 0, 0, 1], rows, np.zeros(4), bounds+[(0., None)])
    if low is None:
        return None
    rows[2:] *= -1
    high = lp([0, 0, 0, -1], rows, np.zeros(4), bounds+[(0., None)])
    assert high is not None
    if high[3] <= 1.e-10:
        return None
    # The previous independent feasibility test excluded a simultaneous
    # 0.03 dex match to the absolute scale. A solution must lie on one side.
    limit = max(low[3], 1/high[3])
    assert limit > tol
    pars = (low if low[3] >= 1/high[3] else high)[:3]
    x, y = A@pars
    assert min(x, y) > 0 and abs(np.log10(x/y)) < .03000001
    np.testing.assert_allclose(max(abs(np.log10([x, y]))), np.log10(limit), atol=1.e-8)
    rhs = np.array([limit, limit, -1/limit, -1/limit, 0., 0.])
    v = np.vstack([A, -A, wedges])
    assert lp(np.zeros(3), v, rhs+1.e-10, bounds) is not None
    h = limit/10**.00001
    assert lp(np.zeros(3), v, [h, h, -1/h, -1/h, 0., 0.], bounds) is None
    return dict(closest_dex=np.log10(limit), gas=pars[0], disc=pars[1], bulge=pars[2],
                inner_ref=x, outer_ref=y)


solutions, marginal = [], []
with ZipFile(Path(sys.argv[1])/"data/sparc/Rotmod_LTG_official.zip") as z:
    paths = {Path(m).name.removesuffix("_rotmod.dat"): m for m in z.namelist() if m.endswith("_rotmod.dat")}
    for name, host in hosts.items():
        with z.open(paths[name]) as f:
            t = np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)
        r, v = t[:, 0], t[:, 1:]
        basis = v*abs(v)/r[:, None]*(1.e6/3.0856775814913673e19/target)
        low = 1-float(host["ed"])/float(host["d"])
        i, j = np.triu_indices(len(r), 1)
        keep = (r[i] > 7) & (r[j]-r[i] >= 2-1.e-10)
        assert int(host["geometric"]) == keep.sum()
        for p, q in zip(i[keep], j[keep]):
            A = basis[[p, q]]
            points = A@vertices.T
            a, b = r[p], r[q]
            at_distance = low*a > 7 and low*(b-a) >= 2-1.e-10
            gap = np.rad2deg((b-a)/(1000*float(host["d"])))*3600
            gap *= np.cos(np.deg2rad(min(90., float(host["inc"])+float(host["err_inc"]))))
            row = dict(name=name, a=a, b=b, near=int(host["near"]), prior=int(host["prior"]),
                       pilot=int(host["pilot"]), distance=int(at_distance), window=int(b <= 10.25),
                       minor30=int(at_distance and gap >= 60), robust=int((name, a, b) in robust))
            outcome = best(A)
            if np.all((points.min(axis=1) <= tol) & (points.max(axis=1) >= 1/tol)):
                marginal.append(dict(**row, inner_lo=min(points[0]), inner_hi=max(points[0]),
                                     outer_lo=min(points[1]), outer_hi=max(points[1]),
                                     pair_possible=int(outcome is not None)))
            if outcome is not None:
                solutions.append(dict(**row, **outcome))
assert len(marginal) == 1
assert sum(t["robust"] for t in solutions) == len(robust)
nearest, counts = [], []
groups = {"All": lambda t: True, "Outside 99": lambda t: not (t["prior"] or t["pilot"]),
          "Nearby": lambda t: t["near"] and not t["pilot"], "Mass range": lambda t: t["robust"],
          "Distance": lambda t: t["distance"], "Two beams": lambda t: t["minor30"],
          "Radial window": lambda t: t["window"]}
for label, test in groups.items():
    for name in hosts:
        matches = [t for t in solutions if t["name"] == name and test(t)]
        if matches:
            nearest.append(dict(group=label, **min(matches, key=lambda t:t["closest_dex"])))
    sample = sorted([t for t in nearest if t["group"] == label], key=lambda t:t["closest_dex"])
    counts.append(dict(group=label, number=len(sample), **{f"d_{h}": sum(t["closest_dex"] <= h for t in sample)
                       for h in (.03, .05, .1, .2, .3, .5, .7, 1.)},
                       first=sample[0]["name"] if sample else "", minimum=sample[0]["closest_dex"] if sample else ""))
for key, rows in [("solutions", solutions), ("nearest", nearest), ("marginal", marginal), ("counts", counts)]:
    with open(key+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

plt.rcParams.update({"font.size": 10, "legend.fontsize": 10, "axes.labelsize": 10, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(6.7, 3.7))
fig.subplots_adjust(left=.115, bottom=.17, top=.98, right=.975)
colors = ["#155a86", "#b24419", "#237655", "#6b458b"]
for label, color, style in zip(["All", "Outside 99", "Nearby", "Mass range"], colors, ["-", "--", ":", "-."]):
    vals = sorted(t["closest_dex"] for t in nearest if t["group"] == label)
    xx = [0.]+vals+[2.5]
    yy = [0]+list(range(1, len(vals)+1))+[len(vals)]
    ax.step(xx, yy, where="post", color=color, ls=style, lw=1.9, label=label)
ax.axvspan(0., .03, color="#a6a6a6", alpha=.5)
ax.set(xlim=(0, 2.5), ylim=(0, 1.46*counts[0]["number"]),
       xlabel=r"Maximum offset from the m11b acceleration (dex)", ylabel="Number of galaxies")
ax.tick_params(top=True, right=True, direction="in")
ax.legend(loc="upper left", ncol=2, frameon=False)
fig.savefig("coverage.pdf")
fig.savefig("coverage.png", dpi=150)
print("SPARC_NEAREST_VERIFIED")
