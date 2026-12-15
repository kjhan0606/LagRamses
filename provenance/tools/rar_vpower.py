"""Nearest spherical halo in Gaussian speed distance, with a dual bound.

No measured target speeds. Independent ring noise is a planning model.
The mean inward force defines a speed proxy, not a fitted gas velocity.
"""
from collections import defaultdict
import csv
from fractions import Fraction as F
import hashlib
import json
from math import sin, radians, isqrt, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import nnls
from scipy.special import ndtr, ndtri

from rar_convex import basis, continuum_min, KPC
from rar_convex_pair import continuum, kernel, vector


ROOT = Path(__file__).resolve().parents[1] / "results"
Z = ndtri(.95)
REQUIRED = Z+ndtri(.90)


def columns(r, a, family):
    if family == "convex":
        return basis(r, a)
    assert family == "ordered"
    return np.minimum.outer(r, a)**3/r[:, None]


def verify(r, q, b, s, a, h, w, family):
    """Exact lower bound and an outward speed-distance bound on decimal inputs."""
    r, q, b, s, a, h, w = map(vector, (r, q, b, s, a, h, w))
    assert len(a) == len(h) and min(h) > 0 and min(a) > 0
    if family == "convex":
        continuum(r, w)
        f = kernel
    else:
        def f(x, t):
            return min(x, t)**3/x
        for t in r:
            assert sum(z*f(x, t) for x, z in zip(r, w)) >= 0
    scale = 10**13
    upper, lower = F(0), F(0)
    for x, v, d, e, z in zip(r, q, b, s, w):
        assert e > 0 and v > 0 and z*e**2 < 1
        x2 = d+sum(k*f(x, t) for k, t in zip(h, a))
        assert x2 > 0
        # Round the denominator of |sqrt(x2) - v| downwards.
        low_speed = F(isqrt((x2*scale**2).__floor__()), scale)
        upper += ((x2-v*v)/(e*(low_speed+v)))**2
        lower += z*(d-v*v/(1-e*e*z))
    low = isqrt((max(lower, 0)*scale**2).__floor__())
    high = isqrt((upper*scale**2).__floor__())+1
    assert low <= high
    return low/scale, high/scale


def closest(r, q, b, s, family):
    # h_j are nonnegative central density coefficients. At a fixed
    # point of weighted NNLS, the gradient in squared halo speed
    # is proportional to (V^2-q^2) / [s^2 V(V+q)].
    assert np.all(np.diff(r)>0) and min(q)>0 and min(s)>0 and min(b)>0
    a = r.copy() if family=="ordered" else np.unique(np.r_[r, np.linspace(r[0], r[-1], 35), 2*r[-1], 1.e5])
    v = q.copy()
    for it in range(95):
        K = columns(r, a, family)
        for sub in range(25):
            weight = 1./(s*np.sqrt(v*(v+q)))
            A = K*weight[:, None]
            norm = np.linalg.norm(A, axis=0)
            amp = nnls(A/norm, (q*q-b)*weight, maxiter=5000)[0]/norm
            new = np.sqrt(b+K@amp)
            done = max(abs((new-v)/s)) < 1.e-10
            v = new
            if done:
                break
        w = (1.-q/v)/s**2
        if family == "ordered":
            test, val = a, w@K
            minK = r[0]**2
        else:
            test, val = continuum_min(r, w)
            minK = .4*r[0]**2
        pad = (max(0.,-min(val))+1.e-12)/minK
        w[0] += pad
        if max(w*s*s) < 1.:
            lower = sqrt(max(0., float(w@(b-q*q/(1.-s*s*w)))))
            upper = np.linalg.norm((v-q)/s)
            if upper-lower < 3.e-6:
                break
        if family=="ordered":
            raise ArithmeticError("ordered stationarity")
        a = np.unique(np.r_[a, test[np.isfinite(test)&(val < 0.)]])
    keep = amp > 0
    a, h = a[keep], amp[keep]
    lo, hi = verify(r,q,b,s,a,h,w,family)
    if not 0 <= hi-lo < 1.e-5 or not abs(hi-np.linalg.norm((v-q)/s)) < 1.e-8:
        raise ArithmeticError((lo,hi,family,it,pad,r,q))
    return dict(lo=lo, hi=hi, scales=a.tolist(), coefficients=h.tolist(), dual=w.tolist(),
                speed=v.tolist(), iterations=it+1)


def read(path):
    table = ROOT/path
    expected, = (line.split()[0] for line in (table.parents[1]/"artifacts.sha256").read_text().splitlines()
                 if line.endswith("  products/"+table.name))
    assert hashlib.sha256(table.read_bytes()).hexdigest() == expected
    with table.open() as f:
        return list(csv.DictReader(f))


def col(rows,key):
    return np.array([float(row[key]) for row in rows])


def profiles():
    # One target per baryon realization. Do not count alternative maps,
    # resolutions, apertures or centres as additional observations.
    for i in range(4):
        rows = read(f"ddo133_field_1753130/{i}/products/curves.csv")
        cases = defaultdict(list)
        for row in rows:
            if row["frame"]=="raw":
                cases[tuple(row[k] for k in ("origin","pa_deg","light","gas","mesh"))].append(row)
        assert len(cases)==12
        for key, group in sorted(cases.items()):
            origin, pa, light, gas, mesh = key
            np.testing.assert_array_equal(col(group,"radius_arcsec"), np.arange(11,166,11))
            for start, label in ((66,"broad"),(110,"outer")):
                use = [x for x in group if float(x["radius_arcsec"]) >= start]
                r = col(use,"radius_kpc")
                b, q2, h2 = (col(use,m+"_mean_ms2")*r*KPC/1.e6 for m in ("newton","qumond","nfw"))
                info = dict(galaxy="DDO133", window=label, origin=origin, pa=pa, light=light, gas=gas,
                            grid=mesh, inc=38.9, unit="projected_kms")
                yield info, r, np.sqrt(q2), b, np.sqrt(h2), np.full(len(r),1/sin(radians(38.9)))
    for i in range(6):
        rows = read(f"ddo47_outer_1756508/{i}/products/rings.csv")
        for ml,cells in ((.5,256),(1.,256),(2.,256),(1.,512)):
            group = [x for x in rows if int(x["cells"])==cells and float(x["ml"])==ml]
            np.testing.assert_array_equal(col(group,"arcsec"),np.arange(120,211,15))
            inc = float(group[0]["inc"])
            for offset,label in ((0,"broad"),(2,"outer")):
                use = group[offset:]
                r = col(use,"r")
                b, q2, h2 = (col(use,k)*r*KPC/1.e6 for k in ("bar","q","nfw"))
                np.testing.assert_allclose(q2, col(use,"vq")**2, rtol=1.e-10)
                info = dict(galaxy="DDO47", window=label, origin="fixed", pa="310", light=str(ml),
                            gas=group[0]["map"], grid="fine" if cells==512 else "base",
                            inc=inc, unit="projected_kms")
                yield info, r, np.sqrt(q2), b, np.sqrt(h2), np.full(len(r),1/sin(radians(inc)))
    path = ROOT/"rar_convex_pair_1760388/bounds.json"
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="0ff6cefeaa85e371d7c43850535ba34095ef6fe46acdfd9ba4d959734e93e973"
    for g in json.loads(path.read_text()):
        info = dict(galaxy="NGC2403", window="all", origin="fixed", pa="fixed", light=str(g["ml"]),
                    gas="FR02", grid="fine" if g["cell_pc"]==62.5 else "base", inc=63.,
                    unit="catalog_error_scale")
        r, q, b, s = (np.array(g[k]) for k in ("radii","q","b","sig"))
        yield info, r, q, b, None, s


def main():
    if not __debug__:
        raise ValueError("Assertions required")
    # Analytic controls. A uniform-density core and a sum of convex
    # components can be exactly degenerate with their own speed targets.
    r = np.array([1., 2., 3., 4., 6.])
    for family in ("ordered", "convex"):
        V = np.sqrt(2. + columns(r, r, family) @ np.array([1.,0.,3.,0.,1.]))
        assert closest(r,V,np.full(5,2.),np.ones(5),family)["hi"] < 1.e-7
        assert closest(r,r+1,np.full(5,1.),np.ones(5),family)["lo"] >= 0
    results, fits = [], []
    for n, (info,r,q,b,nfw,s) in enumerate(profiles()):
        if n%12 == 0:
            print(n, info, flush=True)
        report = dict(**info, rings=len(r))
        if nfw is not None:
            report["nominal_nfw"] = float(np.linalg.norm((nfw-q)/s))
        detail = dict(**info, r=r.tolist(), q=q.tolist(), b=b.tolist(), s=s.tolist())
        for family in ("ordered","convex"):
            fit = closest(r,q,b,s,family)
            detail[family] = fit
            report[family+"_lo"] = fit["lo"]
            report[family+"_hi"] = fit["hi"]
            report[family+"_ceiling"] = fit["hi"]/REQUIRED
            report[family+"_power"] = float(ndtr(fit["hi"]-Z))
            report[family+"_accuracy"] = float(ndtr(.5*fit["hi"]))
        assert report["ordered_lo"] <= report["convex_hi"]
        if nfw is not None:
            assert report["convex_lo"] <= report["nominal_nfw"]+1.e-8
        results.append(report)
        fits.append(detail)
    assert len(fits)==148
    for name in ("DDO133","DDO47","NGC2403"):
        for window in ("broad","outer","all"):
            subset = [p for p in results if p["galaxy"]==name and p["window"]==window and p["grid"]=="fine"]
            if not subset:
                continue
            for family in ("nominal_nfw","ordered_hi","convex_hi","convex_ceiling","convex_power"):
                v = [p[family] for p in subset if family in p]
                if v:
                    print(name, window, len(v),family,"min/median/max",min(v), np.median(v), max(v),
                          "near zero",sum(x<1.e-7 for x in v))
    Path("fits.json").write_text(json.dumps(fits, allow_nan=False)+"\n")
    with Path("precision.csv").open("x") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(results)


if __name__ == "__main__":
    main()
