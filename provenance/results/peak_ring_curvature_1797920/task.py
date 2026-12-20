"""Measure how a three-radius change compares with the force and with the mesh change."""
import json
from pathlib import Path
import numpy as np


def delta(r,a):
    # Interpolate in physical radius. The residual is defined even if A changes sign.
    f = (r[1]-r[0])/(r[2]-r[0])
    return a[1]-((1-f)*a[0]+f*a[2])


def rms(a):
    return np.sqrt(np.mean(a*a))


def report(r,a):
    out = []
    for i in (0,1):
        x = r[i:i+3]
        np.testing.assert_allclose(delta(x,3*x+2),0.,atol=1.e-11)
        np.testing.assert_allclose(delta(x,x*x),-(x[1]-x[0])*(x[2]-x[1]),rtol=1.e-13)
        # Two independent ways of forming the difference.
        def residual(group):
            v = group[i:i+3]
            b = delta(x,v)
            slopes = np.diff(v,axis=0)/np.diff(x)[:,None,None]
            other = (slopes[0]-slopes[1])*np.prod(np.diff(x))/(x[2]-x[0])
            np.testing.assert_allclose(b,other,atol=1.e-14*rms(v),rtol=1.e-10)
            return b
        low,shared,fine = [residual(g) for g in a[:,0]]
        check = residual(a[2,1])
        mid = a[2,0,i+1]
        assert mid.shape==fine.shape==(3,343)
        out.append(dict(radii=x.tolist(),signal=rms(fine),acceleration=rms(mid),
            fraction=rms(fine)/rms(mid),absolute_shift=rms(low-fine),relative_shift=rms(low-fine)/rms(fine),
            quadrature_shift=rms(check-fine)/rms(fine),sampling_shift=rms(shared-fine)/rms(fine),
            sign_changes=int(np.sum(np.signbit(low)!=np.signbit(fine))),
            shift_exceeds_signal=int(np.sum(abs(low-fine)>=abs(fine))),
            small_fraction_count=int(np.sum(abs(fine)<1.e-4*rms(mid)))))
    return out


summary = {}
for step in (8,160):
    meta = json.loads(Path(str(step),"summary.json").read_text())
    d = np.load(Path(str(step),"rings.npz"),allow_pickle=False)
    r = d["radii_pc"]
    np.testing.assert_array_equal(r,[365.,729.,1458.,2916.])
    np.testing.assert_array_equal(d["centres"],(np.indices((7,)*3).reshape(3,-1).T-3)*16)
    measurements = {}
    for model in ("q","n","l","q-n"):
        a = (d["q"]-d["n"] if model=="q-n" else d[model])[...,0]
        assert a.shape==(3,2,4,3,343) and np.isfinite(a).all()
        for k,b in enumerate(meta["models"][model]["inward"]):
            np.testing.assert_allclose(rms(a[2,0,k]),b["coarse_vs_fine"]["rms"],rtol=1.e-12,atol=0)
        measurements[model]=report(r,a)
    summary[step] = measurements
print(json.dumps(summary,indent=2,allow_nan=False))
