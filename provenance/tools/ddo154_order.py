"""Directional test on four previously selected DDO 154 radii, in velocity units."""
from contextlib import redirect_stdout
from pathlib import Path
import io
import json

import numpy as np
from scipy.optimize import nnls

with redirect_stdout(io.StringIO()) as log:
    import ddo154_acceleration as a
assert json.loads(log.getvalue()) == json.loads(Path("expected.json").read_text())
raw = np.genfromtxt("forces.csv", delimiter=",", names=True)
assert len(raw) == 96
inner, outer = np.array(a.pairs).T
ix = np.r_[inner, outer]
r = a.r[ix]
factor = np.sqrt(r[2:]/r[:2])
W = np.c_[-np.diag(factor), np.eye(2)]
np.testing.assert_allclose(W@np.sqrt(r), 0., atol=1.e-14)
np.testing.assert_array_equal(a.angles[ix], [150,180,240,270])


def distance(v, cov, sign):
    # The two columns per pair are a constant acceleration boundary
    # in sqrt(g), plus a nonnegative increment at the higher-g radius.
    boundary = np.vstack([np.eye(2), np.diag(factor)])
    increased = np.eye(4)[:,np.arange(2) + 2*int(sign>0)]
    basis = np.c_[boundary, increased]
    L = np.linalg.cholesky(cov)
    A = np.linalg.solve(L, basis)
    b = np.linalg.solve(L, v)
    coef, d = nnls(A, b)
    best = basis @ coef
    assert np.min(best) >= 0 and np.min(sign*W@best) >= -1.e-11
    # Verify the optimum and the distance in the original metric.
    assert np.min(A.T@(A@coef-b)) >= -1.e-9
    np.testing.assert_allclose(coef*(A.T@(A@coef-b)), 0, atol=1.e-9)
    np.testing.assert_allclose(d*d,(best-v)@np.linalg.solve(cov,best-v),atol=1.e-12)
    return float(d)


for sign in [-1,1]:
    assert distance(np.sqrt(r), np.eye(4), sign) < 1.e-12
    test = np.sqrt(r)*[1,1,1.5,1.5]
    exact = np.linalg.norm((W@test)/np.sqrt(np.diag(W@W.T))) if sign<0 else 0.
    np.testing.assert_allclose(distance(test,np.eye(4),sign),exact,atol=1.e-12)

observations, scores, predictions = [], [], []
model = {}
for (h,(box,n)), (b0,q0) in a.A.items():
    f = raw[(raw["height"]==h)&(raw["mesh"]==n)&(raw["box"]==box)]
    np.testing.assert_array_equal(f["arcsec"],a.angles)
    np.testing.assert_allclose([f["baryon"],f["qumond"]],[b0,q0],rtol=2.e-9)
    for profile, t in [("original",0),("fixed_smooth",1)]:
        b = (f["baryon"] - t*f["delta_b"])[ix]
        q = (f["qumond"] - t*f["delta_q"])[ix]
        np.testing.assert_allclose(b,b0[ix],rtol=2.e-9)
        assert np.all(b[:2]>b[2:]) and np.all(b[2:]/b[:2]>=10**-.05)
        # Acceleration in 10^-12 m/s^2. The scalar estimates use only the ring median.
        fields = dict(newton=b, qumond=q, simple=.5*b*(1+np.sqrt(1+480/b)),
                      empirical=b/(-np.expm1(-np.sqrt(b/120))))
        fields.update({"nfw_"+str(k):b+x[ix] for k,x in a.dark.items()})
        for name, g in fields.items():
            v = np.sqrt(g/a.scale[ix])
            dv = W@v
            dg = g[2:]-g[:2]
            np.testing.assert_allclose(dv*(v[2:]+factor*v[:2])*a.scale[outer],dg,atol=1.e-12)
            if name != "qumond":
                assert np.all(dg<0)
            model[h,box,n,profile,name] = v
            predictions.append(dict(height=h,box=box,mesh=n,profile=profile,model=name,
                                    dg1=dg[0],dg2=dg[1],dv1=dv[0],dv2=dv[1]))

for label,v0,e0 in [("circular",a.vc,a.ec),("rotation",a.vr,a.er),("rotation_fixed",a.vr,a.ec)]:
    v, e = v0[ix], e0[ix]
    for corr in ("diagonal","exponential_1kpc"):
        S = np.outer(e,e)*(np.eye(4) if corr=="diagonal" else np.exp(-abs(r[:,None]-r)))
        C = W@S@W.T
        obs = W@v
        err = np.sqrt(C.diagonal())
        observations.append(dict(data=label,corr=corr,dv1=obs[0],dv2=obs[1],err1=err[0],err2=err[1],
                                 correlation=C[0,1]/np.prod(err),to_rising=distance(v,S,1),
                                 to_falling=distance(v,S,-1)))
        def norm(x):
            return float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(C),W@x)))
        for (h,box,n,profile,name),u in model.items():
            if name == "newton":
                continue
            qu = model[h,box,n,profile,"qumond"]
            # One shared normalization for all four speeds as a shape check.
            k = u@np.linalg.solve(S,v)/(u@np.linalg.solve(S,u))
            assert k>0
            resid = v-k*u
            scores.append(dict(data=label,corr=corr,height=h,box=box,mesh=n,profile=profile,
                               model=name,from_q=norm(u-qu),from_data=norm(u-v),scale=k,
                               shape=float(resid@np.linalg.solve(S,resid))))
for key, rows in [("predictions",predictions),("observations",observations),("scores_order",scores)]:
    a.write_csv(key+".csv",rows)
assert len(predictions)==352 and len(scores)==2016
summary = dict(observations=observations, predictions={}, scores={}, sensitivity={})
for label in ("newton","qumond","simple","empirical","nfw"):
    group=[x for x in predictions if x["model"].startswith(label)]
    summary["predictions"][label]={s:{k:a.span([x[k] for x in group if s=="all" or
        (x["box"]==64 and x["mesh"]==1024 and x["profile"]=="original")])
        for k in ("dg1","dg2","dv1","dv2")} for s in ("all","fine")}
    if label!="newton":
        fine=[x for x in scores if x["model"].startswith(label) and x["box"]==64 and x["mesh"]==1024
              and x["profile"]=="original" and x["data"]=="circular"]
        summary["scores"][label]={k:a.span([x[k] for x in fine]) for k in ("from_q","from_data","shape")}
for key, other in [("refine",(64,1024,"original")),("box",(128,1024,"original")),
                   ("smooth",(64,1024,"fixed_smooth"))]:
    d=[]
    for h in a.heights:
        ref = model[h,64,1024 if key=="smooth" else 512,"original","qumond"]
        d.append(abs(W@(ref-model[h,*other,"qumond"])))
    summary["sensitivity"][key]=np.max(d,axis=0).tolist()
print(json.dumps(summary,indent=2,allow_nan=False))
