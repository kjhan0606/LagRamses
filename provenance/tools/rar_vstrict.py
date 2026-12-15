"""Analytic sphere mixtures for exact outer force matches on masked maps.

Use original acceleration decimals and shell ordering independently of the
Gaussian fit. Check grid-induced changes and construct finite mass examples.
"""
from fractions import Fraction as F
import csv
from math import sqrt
from pathlib import Path
import json

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr, ndtri

from rar_vpower import read, REQUIRED


def inputs(f):
    if f["galaxy"]=="DDO47":
        i = 2*[37.4,30.,55.].index(f["inc"])+["NA","R"].index(f["gas"])
        data = read(f"ddo47_outer_1756508/{i}/products/rings.csv")
        n = 512 if f["grid"]=="fine" else 256
        key = "r","q","bar"
        sel = [row for row in data if int(row["cells"])==n and row["ml"]==f["light"]
               and int(row["arcsec"]) >= {"broad":120,"outer":150}[f["window"]]]
    else:
        i = 2*["p3","iorio"].index(f["origin"])+["0","20"].index(f["pa"])
        data = read(f"ddo133_field_1753130/{i}/products/curves.csv")
        key = "radius_kpc","qumond_mean_ms2","newton_mean_ms2"
        sel = [row for row in data if row["mesh"]==f["grid"] and row["light"]==f["light"]
               and row["gas"]==f["gas"] and row["frame"]=="relative"
               and float(row["radius_arcsec"]) >= {"broad":66,"outer":110}[f["window"]]]
    rows = [[F(row[k]) for k in key] for row in sel]
    r = [x for x,q,b in rows]
    np.testing.assert_array_equal([float(x) for x in r], f["r"])
    # G*M in kpc (km/s)^2, using accelerations in m/s^2.
    m = [x*x*(q-b)*F("3.0856775814913673e13") for x,q,b in rows]
    np.testing.assert_allclose([float(x) for x in m], np.array(f["r"])*(np.array(f["q"])**2-f["b"]),
                               atol=0., rtol=1.e-12)
    return r, m


def order(r, mass):
    # A M = consecutive density drops, ending at zero outside the last radius.
    x = [F(0)]+[R**3 for R in r]
    n = len(r)
    A = []
    for i in range(n):
        row = [F(0)]*n
        row[i] += 1/(x[i+1]-x[i])
        if i:
            row[i-1] -= 1/(x[i+1]-x[i])
        if i+1<n:
            row[i] += 1/(x[i+2]-x[i+1])
            row[i+1] -= 1/(x[i+2]-x[i+1])
        A.append(row)
    drops = [sum(a*m for a,m in zip(row,mass)) for row in A]
    # Profile-independent componentwise relative distance to any active facet.
    eps = min(drop/sum(abs(a)*m for a,m in zip(row,mass)) for drop,row in zip(drops,A))
    for R, M in zip(r,mass):
        assert sum(c*min(R,x)**3 for c,x in zip(drops,r)) == M
    return drops, eps


def smooth(r, mass):
    # These finite p are demonstrations. Strict positivity in the p=infinity
    # limit proves existence independently of the numerical search.
    r = np.array(list(map(float,r)))
    m = np.array(list(map(float,mass)))
    for p in (2**j for j in range(1,21)):
        z = np.log(r[:,None]/r)
        K = r[:,None]**3*np.exp((-3./p)*np.logaddexp(0.,p*z))
        if np.linalg.cond(K) > 1.e10:
            continue
        c = np.linalg.solve(K,m)
        if np.min(c) <= 1.e-9*np.max(c):
            continue
        assert np.max(abs(K@c/m-1)) < 1.e-10
        # Integrate inside each break and through every narrow transition.
        def rho4piG(t):
            return 3*float(c @ np.exp(-(1.+3./p)*np.logaddexp(0.,p*np.log(t/r))))
        cuts = np.unique(np.r_[r, r*np.exp(-24./p), r*np.exp(24./p)])
        approx = [quad(lambda t:t*t*rho4piG(t),0.,x,points=cuts[cuts<x],limit=200,
                       epsabs=1.e-10,epsrel=1.e-11)[0] for x in r]
        err = float(np.max(abs(np.array(approx)/m-1.)))
        assert err < 1.e-9
        return dict(p=p, coeff=c.tolist(), quad_error=err)
    raise RuntimeError("No finite p example")


def main():
    assert __debug__
    fits = json.loads(Path("fits.json").read_text())
    assert len(fits)==148
    out, examples = [], []
    for i,f in enumerate(fits):
        if f["galaxy"]=="NGC2403":
            continue
        r, mass = inputs(f)
        assert all(x > 0 for x in mass)
        drops, eps = order(r, mass)
        assert eps != 0 and ((eps>0)==(f["ordered"]["hi"] < 1.e-7))
        result = {k:f[k] for k in ("galaxy","window","origin","pa","light","gas","grid","inc")}
        result.update(row=i, margin=float(eps), exact=int(eps>0))
        if eps>0:
            model = smooth(r,mass)
            result.update(p=model["p"],quad_error=model["quad_error"])
            examples.append(dict(row=i,r=f["r"], gm_kpc_kms2=[float(m) for m in mass],
                                 drops=[float(c) for c in drops], **model))
        out.append(result)
    assert len(out)==144
    with Path("strict.csv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(out[0])+[x for x in ("p","quad_error") if x not in out[0]],
                         lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    Path("smooth.json").write_text(json.dumps(examples,allow_nan=False)+"\n")
    for name in ("DDO47","DDO133"):
        for window in ("broad","outer"):
            for grid in ("base","fine","wide"):
                s=[x for x in out if x["galaxy"]==name and x["window"]==window and x["grid"]==grid]
                if not s:
                    continue
                p=[x["p"] for x in s if x["exact"]]
                print(name, window, grid, len(p), "/", len(s), "margin",min(x["margin"] for x in s),
                      max(x["margin"] for x in s),"p",min(p, default=0),max(p,default=0))
    print("largest relative quadrature error", max(x["quad_error"] for x in examples))
    # Two different galaxies, exactly one field per galaxy. In the optimistic
    # independent noise experiment disjoint targets give distances in quadrature.
    for window in ("broad","outer"):
        for family in ("ordered","convex"):
            def distances(name):
                return [p[family]["hi"] for p in fits if p["galaxy"]==name and
                        p["grid"]=="fine" and p["window"]==window]
            both = [sqrt(x*x+y*y) for x in distances("DDO47") for y in distances("DDO133")]
            assert len(both)==96
            for fn in (min,max):
                d=fn(both)
                print("pair", window, family, fn.__name__, "distance", d, "precision ceiling",
                      d/REQUIRED, "power ceiling at 1 km/s", ndtr(d-ndtri(.95)))


if __name__ == "__main__":
    main()
