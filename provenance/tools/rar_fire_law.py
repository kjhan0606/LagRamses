"""Test local laws at four fixed radii after allowing a smooth power law in radius."""
import csv
import sys
from itertools import product
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtri


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def radii(t):
    return np.array([float(t[k]) for k in "abcd"])


def coefficients(r):
    a, b = np.diff(np.log10(r.reshape(2, 2)), axis=1).ravel()
    w = np.array([-b, b, a, -a])/(a+b)
    np.testing.assert_allclose([sum(w), w@np.log10(r), abs(w).sum()], [0,0,2], atol=1.e-13)
    return w


def local(g):
    return np.log10(g / (-np.expm1(-np.sqrt(g/1.2e-10))))


def envelope(x, w, lo=.5, hi=1.):
    # Free intercept and three independent slopes, ordered in log gbar.
    order = np.argsort(x)
    dx = np.diff(x[order])
    design = (np.arange(4)[:, None] > np.arange(3)) * dx
    design = design[np.argsort(order)]
    a = w @ design
    low, high = np.minimum(lo*a, hi*a).sum(), np.maximum(lo*a, hi*a).sum()
    test = np.array(list(product([lo, hi], repeat=3))) @ a
    np.testing.assert_allclose([low, high], [test.min(), test.max()], atol=1.e-12)
    return low, high, design


def fit(r, y, design, lo, hi):
    # Full four-point test. Two independent residual coordinates remain
    # after removing the intercept and a term linear in log radius.
    A = np.column_stack((np.ones(4), np.log10(r/r.mean()), design))
    z = y-y.mean()
    rows = np.column_stack([np.vstack([A,-A]), -np.ones(8)])
    result = linprog([0]*A.shape[1]+[1], A_ub=rows, b_ub=np.r_[z,-z],
                     bounds=[(None,None)]*2+[(lo,hi)]*design.shape[1]+[(0,None)], method="highs",
                     options={"primal_feasibility_tolerance":1.e-10})
    assert result.success
    error = z-A@result.x[:-1]
    np.testing.assert_allclose(abs(error).max(), result.fun, rtol=0, atol=1.e-9)
    return result.fun, result.x[1]


fire, precision = [], []
fields = {(int(t["n"]),float(t["R"])): [float(t[k]) for k in ("bar","total","Q")] for t in read("m11b_fields")}
for t in read("fire"):
    assert t["host"] == "m11b"
    n, r = int(t["n"]), radii(t)
    w = coefficients(r)
    g, total, q = np.array([fields[n,u] for u in r]).T
    x, empirical = np.log10(g), local(g)
    D = np.column_stack([np.ones(4), np.log10(r)])
    U = np.linalg.qr(D, mode="complete")[0][:,2:]
    for label, value in (("Q",np.log10(q)), ("total",np.log10(total))):
        C = w @ value
        np.testing.assert_allclose(C, float(t[label]), atol=1.e-12)
        for lo, hi in ((.5,1.), (0.,1.)):
            lower, upper, matrix = envelope(x, w, lo, hi)
            assert lower-1.e-12 <= w@empirical <= upper+1.e-12
            gap = max(0., lower-C, C-upper)
            err, slope = fit(r, value, matrix, lo, hi)
            assert err >= gap/2-1.e-9
            fire.append(dict(n=n,model=label,min_slope=lo,max_slope=hi,low=lower,high=upper,
                             contrast=C,outside=gap,minimum_max_error_dex=err,radius_slope=slope))
    for label, compare in (("total",np.log10(total)), ("empirical",empirical)):
        delta = np.log10(q)-compare
        one = abs(w@delta)/np.linalg.norm(w)
        two = np.linalg.norm(delta@U)
        assert one <= two+1.e-12
        np.testing.assert_allclose(two, np.linalg.norm(delta-D@np.linalg.lstsq(D,delta,rcond=None)[0]),atol=1.e-12)
        # Independent, equal log-speed errors, known forces and an optimal binary test.
        factor = np.log(10)*100/(4*ndtri(.9))
        precision.append(dict(n=n,alternative=label,contrast=w@delta,norm_one=one,norm_two=two,
                              sigma_logV_pct_one=one*factor,sigma_logV_pct_two=two*factor))
save("law",fire)
save("precision",precision)

hosts = {r["name"]:r for r in read("hosts") if r["subset"]=="outer"}
headers = {}
for host, prefix, target in (("NGC0247","LVHIS007","n247_9"),("NGC1003","NGC1003","ngc1003")):
    lines = Path(prefix+".head.cards").read_text().splitlines()
    meta = {s[:8].strip():s[10:] for s in lines}
    assert len(meta)==5 and target in meta["OBJECT"] and "BEAM" in meta["BUNIT"]
    headers[host] = [3600*float(meta[k].split("/")[0]) for k in ("BMAJ","BMIN")]
    assert headers[host][0]>=headers[host][1]>0

vertices = np.array(list(product((.8,1.2),(.3,.7),(.5,.9))))
quartets = read("quartets")
allowed = [t for t in quartets if int(t["distance"]) and int(t["possible"])]
examples, beams = [], []
with ZipFile(Path(sys.argv[1])/"data/sparc/Rotmod_LTG_official.zip") as z:
    files = {Path(m).name.removesuffix("_rotmod.dat"):m for m in z.namelist() if m.endswith("_rotmod.dat")}
    for name in sorted(set(t["name"] for t in allowed)):
        with z.open(files[name]) as f:
            data = np.loadtxt(f, usecols=(0,3,4,5), ndmin=2)
        a = data[:,1:]
        field = dict(zip(data[:,0], a*abs(a)/data[:,0,None]*(1.e6/3.0856775814913673e19)))
        host = hosts[name]
        d, inc, ei = [float(host[k]) for k in ("d","inc","err_inc")]
        for t in [p for p in allowed if p["name"]==name]:
            r = radii(t)
            w = coefficients(r)
            A = np.array([field[v] for v in r])
            # The ratio limits are homogeneous inequalities. Shrink the box
            # uniformly about its midpoint until every vertex is feasible.
            center = vertices.mean(axis=0)
            H = np.vstack([A-10**.03*A[[1,0,3,2]], -A])
            h = H@center
            direction = H@(vertices-center).T
            if int(t["nominal"]):
                assert h.max()<=1.e-23
                j,k = np.where(direction>0)
                fraction = min(1., np.min(-h[j]/direction[j,k]))
                assert fraction>=0 and (fraction==1.)==bool(int(t["robust"]))
                def test(f):
                    y = A@(center+f*(vertices-center)).T
                    return y.min()>0 and np.max(abs(np.log10(y[::2]/y[1::2]))) <= .0300000001
                assert test(fraction)
                if fraction<.99999:
                    assert not test(fraction+1.e-5)
                g = A@center
                lower,upper,_ = envelope(np.log10(g),w)
                value = w@local(g)
                assert lower-1.e-12 <= value <= upper+1.e-12
                np.testing.assert_allclose(value, float(t["empirical_at_example"]), atol=1.e-11)
            else:
                fraction,lower,upper,value = (np.nan,)*4
            angular = 3600*np.rad2deg(np.diff(np.sort(r)).min()/(1000*d))
            minor = angular*np.cos(np.deg2rad(min(90.,inc+ei)))
            np.testing.assert_allclose(minor, float(t["minor_arcsec"]), atol=1.e-10)
            record = {k:t[k] for k in ("name","prior","a","b","c","d","nominal","robust","worst_dex")}
            examples.append(dict(**record,beam=minor/2,box_fraction=fraction,low=lower,high=upper,empirical=value))
            if name in headers and minor>=12:
                major,small = headers[name]
                # Best possible largest deprojected width occurs with the short
                # axis along the projected minor axis, even at the low inclination.
                best = max(major, small/np.cos(np.deg2rad(inc-ei)))
                beams.append(dict(**record, major=major,minor=small,gap=angular,beam_limit=minor/2,
                                  deprojected_best=best,optimistic_beams=angular/best))
save("limits",examples)
save("beams",beams)
summary = []
for name in sorted(set(t["name"] for t in examples)):
    nominal = [t for t in examples if t["name"]==name and int(t["nominal"])]
    for width in (0, 1, 2, 3, 6):
        eligible = [t for t in nominal if t["beam"]>=width]
        if eligible:
            best = min(eligible,key=lambda t:(-t["box_fraction"],-t["beam"],abs(t["empirical"])))
            summary.append(dict(minimum_beam=width, **best))
save("best",summary)
print("SPARC_LAW_VERIFIED")
