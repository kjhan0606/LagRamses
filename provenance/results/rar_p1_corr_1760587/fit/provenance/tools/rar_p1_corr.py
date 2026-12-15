"""Compare three-ring fits over correlation matrices with fixed marginal errors.

Run on a compute node. The unit vectors giving the most adverse correlations
have dimension at most two. Mixing in independent noise yields nonsingular
witnesses whenever the linear numerator changes sign.
"""
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent / "results"
BASE = "measured_inner_plus_outer_exponential"
SOURCES = ("S4G_asymptotic", BASE, "Dale_table2")
DIFF = np.diff(np.eye(3), axis=0)


def read(path):
    with (ROOT / path).open() as stream:
        return list(csv.DictReader(stream))


def ary(rows, key):
    return np.array([float(r[key]) for r in rows])


def matrix(x, y, t):
    return np.array([[1., x, t], [x, 1., y], [t, y, 1.]])


def distances(corr, s, rq, rn):
    cov = DIFF @ (s[:, None] * corr * s[None, :]) @ DIFF.T
    return np.array([r @ np.linalg.solve(cov, r) for r in (rq, rn)]) ** .5, np.linalg.det(cov)


def coefficients(s, rq, rn):
    # r = (d_2-d_1,d_3-d_2). Contract the adjugate with r on both sides.
    def factors(r):
        v = s * (np.array([-r[1], r[0]]) @ DIFF)
        return np.array([v@v, 2*v[0]*v[1], 2*v[1]*v[2], 2*v[0]*v[2]])
    return (factors(rq)-factors(rn))/np.linalg.det((DIFF*s**2) @ DIFF.T)


def eval_num(coef, corr):
    return coef @ [1., corr[0, 1], corr[1, 2], corr[0, 2]]


def adverse(coef, equal=False):
    # With end-ring unit vectors fixed at dot product t, choose the middle
    # vector opposite a*v1+b*v3. Minimize d*t-sqrt(a^2+b^2+2*a*b*t).
    # For equal adjacent correlations, first symmetrize the objective.
    c, a, b, d = coef
    if equal:
        a = b = (a+b)/2
    choices = [-1., 1.]
    if d and a*b/d > 0:
        t = ((a*b/d)**2-a*a-b*b)/(2*a*b)
        if -1 < t < 1:
            choices.append(t)
    def value(t):
        return d*t - np.hypot(a+b*t, b*np.sqrt(1.-t*t))
    t = min(choices, key=value)
    h = np.hypot(a+b*t, b*np.sqrt(1.-t*t))
    x, y = (-(a+b*t)/h, -(b+a*t)/h) if h else (0., 0.)
    R = matrix(x, y, t)
    if equal:
        R = .5*(R+R[::-1, ::-1])
    assert np.linalg.eigvalsh(R)[0] > -1.e-11
    f = eval_num(coef, R)
    np.testing.assert_allclose(c+value(t), f, atol=1.e-11)
    # Dual certificate: off-diagonal objective matrix less its diagonal
    # Lagrange multipliers must be positive semidefinite.
    A = (matrix(a, b, d)-np.eye(3))*.5
    dy = np.diag(A@R)
    assert np.linalg.eigvalsh(A-np.diag(dy))[0] >= -1.e-9
    np.testing.assert_allclose(c+dy.sum(), f, atol=1.e-11)
    return f, R


def decreasing(coef):
    # 0 <= t <= u and 2*u^2-1 <= t. Edges and the stationary point.
    c, a, b, d = coef
    choices = [(0., 0.), (2**-.5, 0.), (1., 1.)]
    if d > 0:
        u = -(a+b)/(4*d)
        if 2**-.5 < u < 1:
            choices.append((u, 2*u*u-1))
    return min((c+(a+b)*u+d*t, u, t) for u, t in choices)


def profile(key, q, h, velocities, s):
    def residual(r):
        return DIFF @ (2*np.log10(velocities / np.array([float(r[k]) for k in ("v36", "v72", "v108")])))
    rq, rn = residual(q), residual(h)
    coef = coefficients(s, rq, rn)
    c, a, b, d = coef
    baseline, det0 = distances(np.eye(3), s, rq, rn)
    np.testing.assert_allclose(baseline, [float(row[key]) for row in (q,h)], atol=1.e-11, rtol=1.e-11)
    np.testing.assert_allclose(c, baseline[0]**2-baseline[1]**2, atol=1.e-11)
    out = dict(metric=key, Q=baseline[0], NFW=baseline[1], c=c, a=a, b=b, d=d)
    def verify(r):
        pair, det = distances(r, s, rq, rn)
        assert np.linalg.eigvalsh(r)[0] > 1.e-9 and det>0
        np.testing.assert_allclose(eval_num(coef, r), (pair[0]**2-pair[1]**2)*det/det0,
                                   atol=2.e-11, rtol=1.e-11)
        return pair
    for label, equal in (("all",False), ("equal",True)):
        f, r = adverse(coef, equal)
        # If the independent case favours the halo and f<0, the threshold
        # is the exact independent fraction at a limiting tie.
        eps = -f/(c-f) if f<0<c else (0. if c>0 else 1.)
        trial = eps/2 if 0<eps<1 else .1
        test = (1-trial)*r+trial*np.eye(3)
        qd, hd = verify(test)
        if 0<eps<1:
            assert qd<hd
            qtie, htie = verify((1-eps)*r+eps*np.eye(3))
            np.testing.assert_allclose(qtie, htie, atol=1.e-9)
        out.update({label+"_"+k:v for k,v in dict(min=f,independent=eps,
                     r12=test[0,1], r23=test[1,2], r13=test[0,2], Q=qd, NFW=hd).items()})
    v, u, t = decreasing(coef)
    out.update(decreasing_min=v, decreasing_u=u, decreasing_t=t)
    # Exponential, Gaussian and arbitrary finite mixtures within each
    # family. The end-ring correlation equals u**p on each component.
    for tag, p in (("exp",2), ("gauss",4)):
        us = [0.,1.]
        if d>0 and 0<-(a+b)<p*d:
            us.append((-(a+b)/(p*d))**(1/(p-1)))
        val, u = min((c+(a+b)*u+d*u**p, u) for u in us)
        out[tag+"_min"] = val
        out[tag+"_u"] = u
        for u in (.5,.8,.9,.95,.99):
            qd, hd = verify(matrix(u,u,u**p))
            out[tag+str(u)] = qd-hd
    return out


def main():
    ref = read("ddo52_hi_refit_1746289/products/comparison.csv")
    ref = [r for r in ref if float(r["radius_arcsec"]) in (36,72,108)]
    np.testing.assert_array_equal(ary(ref, "radius_arcsec"), [36,72,108])
    obs = ary(ref,"vcirc_published_km_s")
    err = ary(ref,"vcirc_published_sigma_km_s")
    refit = np.hypot(ary(ref,"vrot_refit_km_s"),ary(ref,"vadrift_published_km_s"))
    np.testing.assert_allclose(refit,ary(ref,"vcirc_using_published_drift_km_s"),rtol=1.e-14)
    s = 2*err/(obs*np.log(10))
    all_rows = read("ddo52_mass_audit_1759626/predictions.csv")
    frozen = read("rar_marginal_1759449/ddo52.csv")
    output=[]
    for phase, rows, meshes, sources, masses in (("baseline",frozen,[128,256,512],[BASE],[.5]),
                         ("mass",all_rows,[256,512],SOURCES,[.5,.7])):
        for w,mesh,src,ml in product(("natural","robust"),meshes,sources,masses):
            group=[r for r in rows if r.get("map",r.get("weighting"))==w and int(r["mesh"])==mesh
                   and r.get("region","full_ring")=="full_ring" and r.get("photometry",BASE)==src
                   and float(r.get("ml",.5))==ml and r.get("assignment")!="held"]
            q,=[r for r in group if r["model"]=="qumond"]
            halos=[r for r in group if r["model"]=="nfw_plus_baryons"]
            assert len(group)==10 and len(halos)==9
            assert {(float(r["ds"]),float(r["dc"])) for r in halos}==set(product([-.15,0.,.15],[-.11,0.,.11]))
            for halo in halos:
                for key, data in (("D_shape",obs), ("D_refit_same_weights",refit)):
                    out=profile(key,q,halo,data,s)
                    output.append(dict(phase=phase,weighting=w,mesh=mesh,source=src,ml=ml,
                                  ds=float(halo["ds"]),dc=float(halo["dc"]),**out))
    assert len(output)==540
    with open("bounds.csv","x",newline="") as stream:
        writer=csv.DictWriter(stream,output[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    report={}
    for phase,key,selection in product(("baseline","mass"),("D_shape","D_refit_same_weights"),("nominal","sampled")):
        group=[r for r in output if r["phase"]==phase and r["metric"]==key and
               (selection=="sampled" or (r["ds"]==0 and r["dc"]==0))]
        stats={"n":len(group)}
        for k in ("c","all_min","equal_min","decreasing_min","exp_min","gauss_min","all_independent","equal_independent"):
            v=[r[k] for r in group]
            stats[k]=[float(min(v)),float(max(v)),sum(float(x)>0 for x in v)]
        report["_".join((phase,key,selection))]=stats
    Path("summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("Verified 540 pairs with two independent Mahalanobis distance formulae and dual bounds.")


if __name__=="__main__":
    main()
