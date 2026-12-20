"""Bracket the m11b reference acceleration over all archived mass variants and force grids."""
import csv
from pathlib import Path
from zipfile import ZipFile
import sys
import numpy as np
from scipy.optimize import linprog


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


ref = {float(t["radius"]): float(t["bar"]) for t in read("profiles") if t["axis"] == "none"}
scale = np.sqrt(ref[8.25]*ref[10.25])
targets = []
for data in ["mass", "neutral"]:
    variants = {}
    for t in read(data):
        r = float(t["radius"])
        if r not in (8.25, 10.25):
            continue
        tag = t["mode"] if data == "neutral" else (t["fs"]+"_"+t["fg"])
        if data == "mass":
            assert min(float(t[c]) for c in ("star", "gas")) > 0.
            pred = float(t["fs"])*float(t["star"])+float(t["fg"])*float(t["gas"])
            np.testing.assert_allclose(pred, float(t["bar"]), rtol=1.e-8, atol=0.)
        variants.setdefault((int(t["n"]), tag), {})[r] = float(t["bar"])
    for (n, tag), fields in variants.items():
        g1, g2 = fields[8.25], fields[10.25]
        assert abs(np.log10(g2/g1)) <= .03
        targets.append(dict(data=data, n=n, tag=tag, g1=g1, g2=g2, scale=np.sqrt(g1*g2)/scale))
assert len(targets) == 48
write("targets", targets)
# Every admissible reference in each family lies in this interval.
# Include gaps between the scenarios as a conservative enlargement.
limits = (min(t["scale"] for t in targets), max(t["scale"] for t in targets))
tol = 10**.03
bounds = [(.8, 1.2), (.3, .7), (.5, .9), limits]
solutions = read("solutions")
profiles = {}
with ZipFile(Path(sys.argv[1])/"data/sparc/Rotmod_LTG_official.zip") as z:
    paths = {Path(m).name.removesuffix("_rotmod.dat"): m for m in z.namelist() if m.endswith("_rotmod.dat")}
    for name in sorted({t["name"] for t in solutions}):
        with z.open(paths[name]) as f:
            q = np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)
        r, v = q[:, 0], q[:, 1:]
        profiles[name] = dict(zip(r, v*abs(v)/r[:, None]*(1.e6/3.0856775814913673e19/scale)))
rows = []
for t in solutions:
    name = t["name"]
    a, b = float(t["a"]), float(t["b"])
    g = profiles[name]
    x, y = g[a], g[b]
    def feasible(k):
        # Lower and upper bounds for both SPARC forces relative to a free
        # common reference. The last two rows enforce the within-pair cut.
        L = np.column_stack([np.array([x, y, -x, -y, x-tol*y, y-tol*x]), [-k, -k, 1/k, 1/k, 0., 0.]])
        ans = linprog(np.zeros(4), A_ub=L, b_ub=np.zeros(6), bounds=bounds, method="highs",
                      options={"primal_feasibility_tolerance": 1.e-9})
        assert ans.status in (0, 2), ans.message
        return ans.status == 0
    # If even the closest pair is above the upper envelope or below the
    # lower envelope, the nearest reference must be one of the endpoints.
    scores = np.array([float(t[k]) for k in ("inner_ref", "outer_ref")])
    gap = max(np.log10(scores.max()/limits[1]), np.log10(limits[0]/scores.min()))
    passed = feasible(tol)
    if not passed:
        assert gap > .03
        assert feasible(10**(gap+1.e-6)) and not feasible(10**(gap-1.e-6))
    rows.append(dict(name=name, a=a, b=b, prior=t["prior"], robust=t["robust"], match=int(passed),
                     gap="" if passed else gap))
write("allowed", rows)
summary = []
for label, subset in [("all", rows), ("outside99", [r for r in rows if r["prior"]=="0"]),
                      ("robust", [r for r in rows if r["robust"]=="1"])]:
    nearest = min(subset, key=lambda r: float(r["gap"] or 0))
    summary.append(dict(group=label, hosts=len(set(r["name"] for r in subset)),
                        pairs=len(subset), matches=sum(t["match"] for t in subset),
                        min_SI=limits[0]*scale, max_SI=limits[1]*scale, nearest=nearest["name"],
                        offset=nearest["gap"]))
write("counts", summary)
print("SPARC_MASS_VERIFIED")
