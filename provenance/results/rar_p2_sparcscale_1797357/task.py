"""Does SPARC sample the absolute acceleration of the m11b outer pair?"""
import csv
from itertools import product
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
from scipy.optimize import linprog


def table(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def solve(coeff):
    # Joint linear constraints in units of the reference acceleration.
    inner, outer = coeff
    lhs = np.array([inner, outer, -inner, -outer, outer-tol*inner, inner-tol*outer])
    rhs = np.array([tol, tol, -1/tol, -1/tol, 0., 0.])
    sol = linprog(np.zeros(3), A_ub=lhs, b_ub=rhs, bounds=bounds, method="highs",
                  options={"primal_feasibility_tolerance": 1.e-9})
    assert sol.status in (0, 2), sol.message
    if sol.status == 2:
        return None
    assert (lhs@sol.x <= rhs+1.e-8).all()
    assert (sol.x >= vertices.min(axis=0)-1.e-8).all() and (sol.x <= vertices.max(axis=0)+1.e-8).all()
    return sol.x


g = {float(t["radius"]): float(t["bar"]) for t in table("profiles") if t["axis"] == "none"}
scale = np.sqrt(g[8.25]*g[10.25])
tol = 10**.03
bounds = [(.8, 1.2), (.3, .7), (.5, .9)]
vertices = np.array(list(product(*bounds)))
nom = np.array([1., .5, .7])
# The same mass vector scales the two locations. Independent per-ring
# perturbations below model errors of the force, not local changes of mass.
hosts = {t["name"]: t for t in table("hosts") if t["subset"] == "outer"}
assert len(hosts) == 175
records, robust, feasible = [], [], []
root = Path(sys.argv[1])/"data/sparc"
with ZipFile(root/"Rotmod_LTG_official.zip") as archive:
    paths = {Path(m).name.removesuffix("_rotmod.dat"): m for m in archive.namelist() if m.endswith("_rotmod.dat")}
    assert paths.keys() == hosts.keys()
    for name, host in hosts.items():
        with archive.open(paths[name]) as f:
            data = np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)
        r, v = data[:, 0], data[:, 1:]
        coeff = v*abs(v)/r[:, None]*(1.e6/3.0856775814913673e19/scale)
        ia, ib = np.triu_indices(len(r), 1)
        take = (r[ia] > 7) & (r[ib]-r[ia] >= 2.-1.e-10)
        ia, ib = ia[take], ib[take]
        assert len(ia) == int(host["geometric"])
        vertices_g = coeff@vertices.T
        hi, lo = vertices_g.max(axis=1), vertices_g.min(axis=1)
        match = ((lo[ia] > 0.) & (lo[ib] > 0.) &
                 (vertices_g[ia] <= tol*vertices_g[ib]).all(axis=1) &
                 (vertices_g[ib] <= tol*vertices_g[ia]).all(axis=1))
        assert match.sum() == int(host["all_mass"])
        low = 1-float(host["ed"])/float(host["d"])
        major = np.rad2deg((r[ib]-r[ia])/(1000*float(host["d"])))*3600
        minor = major*np.cos(np.deg2rad(min(90., float(host["inc"])+float(host["err_inc"]))))
        distance = (low*r[ia] > 7) & (low*(r[ib]-r[ia]) >= 2.-1.e-10)
        wide = distance & (minor >= 60.)
        window = r[ib] <= 10.25
        info = dict(name=name, near=int(host["near"]), prior=int(host["prior"]), pilot=int(host["pilot"]))
        def details(k):
            return dict(**info, a=r[ia[k]], b=r[ib[k]], window=int(window[k]),
                        distance=int(distance[k]), minor30=int(wide[k]), robust=int(match[k]))
        for k in np.flatnonzero(match):
            i, j = ia[k], ib[k]
            delta = np.max(abs(np.log10(vertices_g[j]/vertices_g[i])))
            margin = 10**(.03-delta)
            robust.append(dict(**details(k), inner_ref=coeff[i]@nom, outer_ref=coeff[j]@nom,
                               min_ref=min(lo[i], lo[j]), max_ref=max(hi[i], hi[j]),
                               max_mismatch=delta, independent_fraction=(margin-1)/(margin+1)))
        possible = (lo <= tol) & (hi >= 1/tol)
        block = possible[ia] & possible[ib]
        ok = np.zeros(len(ia), bool)
        for k in np.flatnonzero(block):
            mat = coeff[[ia[k], ib[k]]]
            x = solve(mat)
            if x is None:
                continue
            pa, pb = mat@x
            assert max(abs(np.log10([pa, pb, pb/pa]))) <= .03000001
            ok[k] = True
            feasible.append(dict(**details(k), gas=x[0], disc=x[1], bulge=x[2], inner_ref=pa, outer_ref=pb))
        for group, cut in [("outer", np.ones(len(ia), bool)), ("window", window),
                           ("distance", distance), ("minor30", wide)]:
            records.append(dict(**info, group=group, target_si=scale, eligible=int(cut.sum()),
                                intervals=int(sum(block & cut)), joint=int(sum(ok & cut)),
                                joint_robust=int(sum(ok & match & cut))))
counts = []
for name, test in [("all", lambda t: True), ("near_nonpilot", lambda t: t["near"] and not t["pilot"]),
                   ("outside99", lambda t: not t["prior"] and not t["pilot"])]:
    for group in ("outer", "window", "distance", "minor30"):
        subset = [r for r in records if r["group"] == group and test(r)]
        counts.append(dict(sample=name, selection=group, size=len(subset),
                           **{k: sum(t[k] > 0 for t in subset) for k in ("eligible", "intervals", "joint", "joint_robust")}))
for key, rows in [("support", records), ("robust", robust), ("feasible", feasible), ("counts", counts)]:
    with open(key+".csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else list(robust[0])[:10]+
                                ["gas", "disc", "bulge", "inner_ref", "outer_ref"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
print("SPARC_SCALE_VERIFIED")
