"""Bound equal-prior Gaussian mixture classification on DDO 133 outer rings."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from ddo133_tiltgrid import (load, RESULTS, INCLINATION_DEG, S0, D90, R,
                             COLUMNS, load_curves, read_rows, write_csv)
from ddo133_response import data, ALL


def lower(q,h):
    # Integrate the exact class probabilities in bins on several axes.
    m = q.mean(0)-h.mean(0)
    scatter = np.cov(q.T,ddof=0)+np.cov(h.T,ddof=0)
    dirs = [m,np.linalg.solve(2*np.eye(len(m))+scatter,m)]
    dirs.extend(np.linalg.eigh(np.cov(q.T,ddof=0)-np.cov(h.T,ddof=0))[1].T)
    best = .5
    for u in dirs:
        if np.linalg.norm(u)<1.e-14:
            continue
        u = u/np.linalg.norm(u)
        a,b = q@u,h@u
        edges = np.linspace(min(a.min(),b.min())-5,max(a.max(),b.max())+5,257)
        def probs(x):
            cdf = ndtr(edges[:,None]-x).mean(1)
            return np.diff(cdf,prepend=0.,append=1.)
        best = max(best,.5*np.maximum(probs(a),probs(b)).sum())
    return best


def bounds(q,h):
    # One QUMOND row for each source and angle, nine halo offsets per row.
    d = np.linalg.norm(q[:,None]-h,axis=-1)
    h = h.reshape(-1,q.shape[1])
    lo = lower(q,h)
    paired = ndtr(d/2).mean()
    # Taylor remainder of a translated unit Gaussian in L1 is bounded
    # by 2 phi(1) times squared displacement from its mixture mean.
    means = ndtr(np.linalg.norm(q.mean(0)-h.mean(0))/2)
    moment = means + .5*np.exp(-.5)/np.sqrt(2*np.pi)*(q.var(0).sum()+h.var(0).sum())
    hi = min(paired,moment)
    assert .5-1.e-11<=lo<=hi+1.e-11 and hi<=1.
    return dict(lower=lo,upper=hi,paired=paired,moment=moment,
                known_pair_best=ndtr(d.max()/2),n90=int((d>=D90).sum()))


def check():
    q = np.zeros((2,4))
    h = np.zeros((2,9,4))
    h[:,:,1] = 2.
    for key in ("lower","upper"):
        np.testing.assert_allclose(bounds(q,h)[key],ndtr(1.),atol=1.e-12)
    q[1,1] = 2.
    h[1] = 0.
    b = bounds(q,h)
    assert abs(b["lower"]-.5)<1.e-12 and b["paired"]>.8
    h[:] = 0.
    h[:,0,2] = 1.
    h[:,1,2] = -1.
    assert bounds(np.zeros_like(q),h)["lower"]>.5


def run(root,job,out):
    check()
    fields,_ = data(root,1753559)
    grids = {m:data_m[:,ALL.index("point"),0][None] for (m,a),data_m in fields.items()
             if a=="assigned" and m in ("base","fine")}
    prior = read_rows(RESULTS/"ddo133_errors_1753697/products/power.csv")
    err = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(t["radius_arcsec"]) for t in err],R)
    s = np.array([float(t["err_Vc_kms"]) for t in err])
    angles = INCLINATION_DEG+np.array([-2,0,2])
    old = load_curves(root,1753736)*np.sin(np.deg2rad(angles))[:,None,None,None]/S0
    np.testing.assert_allclose(old[1],grids["base"][0],atol=1.e-10,rtol=0.)
    cases = [(m,v) for m,v in grids.items()]+[("base",old)]
    if job:
        for m,v in zip(("base","fine"),load(root,job)):
            np.testing.assert_allclose(v[2],grids[m][0],atol=1.e-10,rtol=0.)
            if m=="base":
                np.testing.assert_allclose(v[::2],old,atol=1.e-10,rtol=0.)
            else:
                cases.append((m,v[::2]))
            cases.append((m,v))
    rows = []
    for rho in (0.,.5,.9):
        c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        w = np.linalg.inv(np.linalg.cholesky(c))
        x = np.column_stack((np.ones(6),np.log(R/R[0])))
        rot = np.linalg.qr(w@x,mode="complete")[0]
        for mesh,v in cases:
            z = v.reshape(-1,19,6)@w.T@rot
            for halo,cols in COLUMNS.items():
                for k,metric in enumerate(("full","offset","shape")):
                    b = bounds(z[:,0,k:],z[:,cols,k:])
                    if len(v)==1:
                        t, = [t for t in prior if (t["halo"],t["mode"],t["mesh"],float(t["rho"]),t["metric"])
                              ==(halo,"matched",mesh,rho,metric)]
                        np.testing.assert_allclose(b["known_pair_best"],float(t["p_max"]),atol=1.e-11,rtol=0.)
                        assert b["n90"]==int(t["n90"])
                    rows.append(dict(mesh=mesh,nodes=len(v),halo=halo,rho=rho,metric=metric,**b))
    out.mkdir()
    write_csv(out/"bounds.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
