"""Compare the signed SPARC baryon components with three simulated profiles."""
import csv
from itertools import product
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from scipy.optimize import linprog

base = Path(sys.argv[1])
data = base/"data/sparc"
SI = 1.e6/3.0856775814913673e19
nominal = np.array([1., .5, .7])
bounds = [(.8, 1.2), (.3, .7), (.5, .9)]
corners = np.array(list(product(*bounds)))
prior = base/"reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv"
with prior.open() as stream:
    used = {row["omitted_galaxy"] for row in csv.DictReader(stream)}
assert len(used) == 99
exposed = {"NGC2403", "NGC7793", "DDO154", "NGC5963"}
hosts = ("m12i", "m12f", "m12m")
ref = {}
for j, host in enumerate(hosts):
    raw = np.genfromtxt(f"ref{j}.csv", names=True, delimiter=",", dtype=None, encoding="utf8")
    t = raw[raw["n"] == 512]
    np.testing.assert_array_equal(t["r"], np.arange(.75, 18., .5))
    assert (t["host"] == host).all() and (t["bar"] > 0).all()
    ref[host] = t


def coverage(r):
    take = (r >= 7) & (r < 14)
    for lo, hi in ((7, 10), (10, 14)):
        v = r[(r >= lo) & (r < hi)]
        if len(v) < 2 or v[0]-lo > 1 or hi-v[-1] > 1 or np.diff(v).max() > 1.5:
            return None
    return take


def mismatch(ratio):
    return np.max(np.abs(np.log10(ratio))) if np.min(ratio) > 0 else np.inf


def feasible(A, tol):
    # A maps three mass coefficients to ratios to the FIRE baryonic field.
    lo, hi = 10**(-tol), 10**tol
    # Maximize the smallest linear slack, with a common vector at all points.
    C = np.vstack([A, -A])
    out = linprog([0,0,0,-1], A_ub=np.column_stack((C, np.ones(len(C)))),
                  b_ub=np.repeat([hi, -lo], len(A)), bounds=bounds+[(None,None)],
                  method="highs", options={"primal_feasibility_tolerance":1.e-9,
                                           "dual_feasibility_tolerance":1.e-9})
    assert out.success
    s = out.x[:3]
    assert all(a-1.e-8 <= x <= b+1.e-8 for x,(a,b) in zip(s,bounds))
    ratios = A@s
    np.testing.assert_allclose(min(hi-ratios.max(), ratios.min()-lo), out.x[-1], atol=1.e-8)
    ok = bool(out.x[-1] >= -1.e-9)
    if ok:
        assert mismatch(ratios) < tol+1.e-8
    return ok, s, out.x[-1]


def save(name, rows):
    with open(name+".csv", "x", newline="") as stream:
        tab = csv.DictWriter(stream, rows[0], lineterminator="\n")
        tab.writeheader()
        tab.writerows(rows)


assert feasible(np.array([[1.,0,0],[1.,0,0]]), .05)[0]
assert not feasible(np.array([[1.2,0,0],[.85,0,0]]), .05)[0]
catalog, tests = [], []
with ZipFile(data/"Rotmod_LTG_official.zip") as archive:
    files = {Path(z).name.removesuffix("_rotmod.dat"):z for z in archive.namelist() if z.endswith("_rotmod.dat")}
    for line in (data/"SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
        if not line.strip():
            continue
        fields = line.split()
        name = fields[0]
        d, err, inc = (float(fields[k]) for k in (2,3,5))
        quality = int(fields[17])
        allowed = quality in (1,2) and 30 <= inc <= 75
        with archive.open(files[name]) as stream:
            t = np.loadtxt(stream, usecols=(0,3,4,5), ndmin=2)
        r, v = t[:,0], t[:,1:]
        assert np.isfinite(t).all() and r[0] > 0 and np.all(np.diff(r)>0) and d > 0 and err >= 0
        comp = SI*v*abs(v)/r[:,None]
        info = dict(name=name, previous=int(name in used), exposed=int(name in exposed),
                    outside=int(name not in used|exposed))
        radii = [r, r*(1-err/d), r*(1+err/d)]
        keep = [coverage(rr) for rr in radii]
        main = allowed and keep[0] is not None
        joint = allowed and all(k is not None for k in keep)
        catalog.append(dict(**info, d=d, err=err, inc=inc, quality=quality, allowed=int(allowed),
                            main=int(main), joint=int(joint)))
        if not main:
            continue
        for host, sim in ref.items():
            for label, count in (("main",1), ("joint",3)):
                if count == 3 and not joint:
                    continue
                A = np.vstack([comp[sel] / np.interp(rr[sel],sim["r"],sim["bar"])[:,None]
                               for rr,sel in zip(radii[:count],keep[:count])])
                fid = mismatch(A@nominal)
                worst = mismatch(A@corners.T)
                last = False
                for tol in (.03, .05, .10):
                    ok, s, slack = feasible(A, tol)
                    assert not last or ok
                    assert fid > tol or ok
                    assert worst+1.e-9 >= fid or not np.isfinite(worst)
                    last = ok
                    tests.append(dict(**info, host=host, sample=label, tol=tol, nominal=int(fid<=tol),
                                      possible=int(ok), entire=int(worst<=tol), nominal_dex=fid,
                                      slack=slack, gas=s[0] if ok else "", disc=s[1] if ok else "",
                                      bulge=s[2] if ok else ""))
assert len(catalog) == len(files) == 175 and {e["name"] for e in catalog} == files.keys()
assert sum(e["previous"] for e in catalog)==99
summary = []
for sample, group, tol in product(("main","joint"), ("all","outside"), (.03,.05,.10)):
    subset = {x["name"] for x in catalog if x[sample] and (group=="all" or x["outside"])}
    rows = [z for z in tests if z["sample"]==sample and z["name"] in subset and z["tol"]==tol]
    assert len(rows) == 3*len(subset)
    counts = {k:len({z["name"] for z in rows if z[k]}) for k in ("nominal","possible","entire")}
    summary.append(dict(sample=sample, group=group, tol=tol, covered=len(subset), **counts))
save("coverage",catalog)
save("fits",tests)
save("counts",summary)
print("MW_SPARC_VERIFIED")
