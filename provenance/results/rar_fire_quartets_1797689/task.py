"""Support for two independent radial differences in the same mass model."""
import csv
from itertools import combinations, product
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from scipy.optimize import linprog


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with open(name+".csv", "x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


bounds = np.array([[.8, 1.2], [.3, .7], [.5, .9]])
vertices = np.array(list(product(*bounds)))
nominal = bounds.mean(axis=1)
tol = 10**.03
hosts = {r["name"]: r for r in read("hosts") if r["subset"] == "outer"}
assert len(hosts) == 175
single = {(r["name"], float(r["a"]), float(r["b"])) for r in read("solutions")}
assert len(single) == 254
conv = 1.e6 / 3.0856775814913673e19


def contrast(r):
    x = np.log10(r)
    a, b = (x[1::2] - x[::2])
    assert min(a, b) > 0
    v = np.array([-b, b, a, -a]) / (a+b)
    np.testing.assert_allclose([v.sum(), v@x, np.abs(v).sum()], [0, 0, 2], atol=2.e-14)
    return v


def empirical(g):
    assert min(g) > 0
    return g / (-np.expm1(-np.sqrt(g/1.2e-10)))


def solution(A):
    # One positive common mass vector must obey all four ratio inequalities.
    # Maximise the minimum radial force (in 10^-12 SI units) to exclude zero.
    tests = A-tol*A[[i ^ 1 for i in range(len(A))]]
    rows = np.block([[tests, np.zeros((len(A), 1))], [-A, np.ones((len(A), 1))]])
    fit = linprog([0, 0, 0, -1], A_ub=rows, b_ub=np.zeros(len(rows)),
                  bounds=bounds.tolist()+[(0, None)], method="highs",
                  options={"primal_feasibility_tolerance": 1.e-9})
    assert fit.status in (0, 2)
    if fit.status == 2 or fit.x[-1] <= 1.e-9:
        return None
    g = A @ fit.x[:3]
    assert g.min() > 0 and abs(np.diff(np.log10(g.reshape(-1, 2)), axis=1)).max() <= .03000001
    return fit.x[:3]


def mismatch(A, mass):
    g = A @ mass
    return np.inf if min(g) <= 0 else abs(np.diff(np.log10(g.reshape(-1, 2)), axis=1)).max()


rows = []
recovered = set()
with ZipFile(Path(sys.argv[1])/"data/sparc/Rotmod_LTG_official.zip") as z:
    files = {Path(k).name.removesuffix("_rotmod.dat"): k for k in z.namelist() if k.endswith("_rotmod.dat")}
    assert files.keys() == hosts.keys()
    for name, host in sorted(hosts.items()):
        with z.open(files[name]) as f:
            data = np.loadtxt(f, usecols=(0, 3, 4, 5), ndmin=2)
        radius, v = data[:, 0], data[:, 1:]
        assert np.all(np.isfinite(data)) and np.all(np.diff(radius)>0)
        A = v*abs(v)/radius[:, None] * (conv * 1.e12)
        pairs = []
        for i, j in combinations(np.flatnonzero(radius>7), 2):
            if radius[j]-radius[i] < 2-1.e-10:
                continue
            pair = A[[i, j]]
            # A necessary, cheap test before solving the simultaneous constraints.
            if np.any(((pair-tol*pair[::-1]) @ vertices.T).min(axis=1)>1.e-9):
                continue
            if solution(pair) is not None:
                pairs.append((i, j))
                recovered.add((name, radius[i], radius[j]))
        d, ed, inc, ei = [float(host[k]) for k in ("d", "ed", "inc", "err_inc")]
        for p, q in combinations(pairs, 2):
            if len(set(p+q)) != 4:
                continue
            r, a = radius[list(p+q)], A[list(p+q)]
            alpha = contrast(r)
            pars = solution(a)
            nom = mismatch(a, nominal)
            worst = max(mismatch(a, m) for m in vertices)
            robust = worst <= .03
            assert robust == bool(((a-tol*a[[1,0,3,2]]) @ vertices.T <= 0).all() and (a@vertices.T > 0).all())
            if robust:
                assert nom <= .03
            if nom <= .03:
                assert pars is not None
            low = (d-ed)/d
            dist = min(r)*low>7 and np.min(r[1::2]-r[::2])*low >= 2-1.e-10
            spacing = min(np.diff(np.sort(r)))
            width = np.rad2deg(spacing/(1000*d))*3600*np.cos(np.deg2rad(min(90., inc+ei)))
            fitted = nominal if nom <= .03 else pars
            local = np.nan if fitted is None else alpha @ np.log10(empirical(a@fitted*1.e-12))
            assert fitted is None or abs(local) <= .03000001
            rows.append(dict(name=name, prior=int(host["prior"]), pilot=int(host["pilot"]), near=int(host["near"]),
                             a=r[0], b=r[1], c=r[2], d=r[3], spacing=spacing, minor_arcsec=width,
                             beam_limit_arcsec=width/2, distance=int(dist), window=int(max(r)<=10.25),
                             possible=int(pars is not None), nominal=int(nom<=.03), robust=int(robust),
                             nominal_dex=nom, worst_dex=worst, empirical_at_example=local,
                             w1=alpha[1], w2=alpha[3]))
assert recovered == single
save("quartets", rows)
counts, targets = [], []
for label, subset in [("all", list(hosts)), ("outside99", [k for k,h in hosts.items() if h["prior"]=="0" and h["pilot"]=="0"]),
                      ("near_nonpilot", [k for k,h in hosts.items() if h["near"]=="1" and h["pilot"]=="0"])]:
    for cut in ("outer", "window", "distance", "beam6", "beam15", "beam30"):
        block = [t for t in rows if t["name"] in subset and (cut=="outer" or
                 (cut=="window" and t["window"]) or (cut=="distance" and t["distance"]) or
                 (cut.startswith("beam") and t["distance"] and t["beam_limit_arcsec"]>=float(cut[4:])))]
        counts.append(dict(group=label, cut=cut, size=len(subset), pairs_alone=len({t["name"] for t in block}),
                           **{k: len({t["name"] for t in block if t[k]}) for k in ("possible","nominal","robust")}))
        if label == "all" and cut in ("outer", "distance"):
            for name in sorted({t["name"] for t in block if t["possible"]}):
                best = min((t for t in block if t["name"] == name and t["possible"]),
                           key=lambda t: (-t["robust"], -t["nominal"], -t["beam_limit_arcsec"], t["worst_dex"]))
                targets.append(dict(cut=cut, **best))
save("counts", counts)
save("targets", targets)

fire = []
for host in ("m11b", "m11q", "m11c", "m11v"):
    fields = {(int(t["n"]), float(t["R"])): np.array([float(t[k]) for k in ("bar", "total", "Q")])
              for t in read(host+"_fields")}
    chosen = [(float(t["a"]), float(t["b"])) for t in read(host+"_choices")
              if int(t["selected"]) and int(t["outer"])]
    for p, q in combinations(chosen, 2):
        if len(set(p+q)) != 4:
            continue
        r = np.array(p+q)
        w = contrast(r)
        for n in (512, 256, 384):
            g = np.array([fields[n, a] for a in r])
            assert g.min()>0 and abs(np.diff(np.log10(g[:,0].reshape(2,2)),axis=1)).max()<=.03
            bar, total, qumond = w @ np.log10(g)
            rar = w @ np.log10(empirical(g[:,0]))
            # Check cancellation with a deliberately large speed normalization and tilt.
            tilted = g*(3.7*(r[:,None]/9.)**.61)**2
            np.testing.assert_allclose(w @ np.log10(tilted), [bar,total,qumond], atol=2.e-14)
            fire.append(dict(host=host,n=n,a=r[0],b=r[1],c=r[2],d=r[3],w1=w[1],w2=w[3],
                             bar=bar,total=total,Q=qumond,empirical=rar,Q_total=qumond-total,Q_empirical=qumond-rar))
save("fire", fire)
print("SPARC_QUARTETS_VERIFIED")
