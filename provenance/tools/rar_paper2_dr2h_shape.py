"""Information in a synthetic contrast with the broad trend removed."""
import sys
import os
from scipy.optimize import brentq
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.linalg import solve_triangular
import rar_paper2_dr2h_spectral as s

assert Path("stress.csv").read_bytes()==Path(sys.argv[5]).read_bytes()
m=s.m
cov=s.joint["autocorrelation_hanning"]
rows=[]
extra=os.environ.get("DR2H_QUADRATIC")=="1"
precision=[]
power_rows=[]
if os.environ.get("DR2H_POWER")=="1":
    from rar_paper2_dr2h_power import forecast
def required_gain(d,accuracy):
    # Multiply inverse noise amplitude at fixed beam, mask and channel basis.
    gain=brentq(lambda f: ndtr(f*d/2).mean()-accuracy,0,1.e5)
    np.testing.assert_allclose(ndtr(gain*d/2).mean(),accuracy,atol=1.e-10,rtol=0)
    return gain
def stats(values):
    lo,mid,hi=np.percentile(values,[16,50,84])
    return dict(p16=lo,median=mid,p84=hi)

def transformed(pair,design,offset):
    q,h=pair
    r=s.radii[offset:]
    x=(r-r.mean())/s.field["beam"]
    diff=(q-h)[:,offset:]
    if design=="full":
        return pair
    if design=="offset":
        resid=diff-diff.mean(axis=1)[:,None]
    elif design=="affine":
        resid=diff-diff.mean(axis=1)[:,None]-np.outer(diff@x,x)/(x@x)
        np.testing.assert_allclose(resid@x,0,atol=1e-9)
    elif design=="quadratic":
        basis=np.column_stack([np.ones_like(x),x,x*x])
        u=np.linalg.qr(basis)[0]
        resid=diff-diff@u@u.T
        np.testing.assert_allclose(resid@basis,0,atol=1e-9)
        third=np.diff(np.eye(len(x)),n=3,axis=0)
        np.testing.assert_allclose(resid,(diff@third.T)@np.linalg.pinv(third.T),atol=1e-9)
    elif design=="endpoints":
        t=(x-x[0])/(x[-1]-x[0])
        resid=diff-(diff[:,0,None]*(1-t)+diff[:,-1,None]*t)
        np.testing.assert_allclose(resid[:,[0,-1]],0,atol=1e-10)
    else:
        raise ValueError(design)
    order=3 if design=="quadratic" else 2
    np.testing.assert_allclose(np.diff(resid,n=order),np.diff(diff,n=order),atol=1e-10)
    avg=(q+h)/2
    half=np.zeros_like(avg)
    half[:,offset:]=resid/2
    assert np.min(avg-abs(half))>0
    return avg+half,avg-half

# Synthetic curves share a pointwise midpoint. Omitting the central ring
# also sets its intrinsic contrast to zero before beam convolution.
idx=np.arange(2048,3072)
for p in m.PRIORS:
    pair=tuple(s.curves[p,k][idx] for k in ("qumond","nfw"))
    for off in (0,1):
        full=None
        chol=np.linalg.cholesky(cov[6*off:,6*off:])
        for method in ("full","offset","affine","endpoints")+(("quadratic",) if extra else ()):
            curves=transformed(pair,method,off)
            if off and method=="full":
                curves=tuple(c.copy() for c in curves)
                curves[0][:,0]=curves[1][:,0]=(pair[0][:,0]+pair[1][:,0])/2
            compressed=[]
            unsupported=[]
            for k,c in zip(("qumond","nfw"),curves):
                values=[]
                for i,v in zip(idx,c):
                    values.append(s.compress(v,i)[:,1:].ravel())
                    unsupported.append(m.streaming_curve(v,s.radii,s.field,s.dispersion[i],s.slope[i])[1])
                compressed.append(np.stack(values))
                if not off and method=="full":
                    np.testing.assert_allclose(compressed[-1],s.record[p][k][idx],atol=1e-11)
            diff=(compressed[0]-compressed[1])[:,6*off:]
            d=np.linalg.norm(solve_triangular(chol,diff.T,lower=True),axis=0)
            np.testing.assert_allclose(d*d,np.sum(diff*np.linalg.solve(cov[6*off:,6*off:],diff.T).T,axis=1),
                                       rtol=1e-8,atol=1e-10)
            assert np.isfinite(d).all()
            if method=="full": full=d
            if os.environ.get("DR2H_POWER")=="1" and method in ("full","quadratic"):
                power_rows.extend(forecast(d,p,6-off,method))
            vdiff=(curves[0]-curves[1])[:,off:]
            rows.append(dict(prior=p,rings=6-off,contrast=method,draws=len(d),**stats(d),
                mean_known_pair_accuracy=ndtr(d/2).mean(),
                fraction_d_ge_3_29=np.mean(d>=3.29),
                median_ratio_to_full=np.median(d/full),
                median_rms_kms=np.median(np.sqrt((vdiff**2).mean(axis=1))),
                max_unsupported_flux=max(unsupported)))
            if extra and method in ("affine","quadratic"):
                precision.append(dict(prior=p,rings=6-off,contrast=method,
                    gain80=required_gain(d,.80),gain90=required_gain(d,.90)))
            print(p,6-off,method,rows[-1]["median"],rows[-1]["mean_known_pair_accuracy"],flush=True)
m.write("shape.csv",[r for r in rows if r["contrast"]!="quadratic"])
if extra:
    assert len(precision)==8 and len(rows)==20
    assert max(r["max_unsupported_flux"] for r in rows)==0
    m.write("quadratic.csv",[r for r in rows if r["contrast"]=="quadratic"])
    m.write("precision.csv",precision)
if power_rows:
    assert len(power_rows)==24
    m.write("power.csv",power_rows)
