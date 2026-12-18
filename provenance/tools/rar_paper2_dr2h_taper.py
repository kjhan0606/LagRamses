"""Information in a synthetic contrast with the broad trend removed."""
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.linalg import solve_triangular
import rar_paper2_dr2h_spectral as s

assert Path("stress.csv").read_bytes()==Path(sys.argv[5]).read_bytes()
m=s.m
cov=s.joint["autocorrelation_hanning"]
rows=[]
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
    elif design=="endpoints":
        t=(x-x[0])/(x[-1]-x[0])
        resid=diff-(diff[:,0,None]*(1-t)+diff[:,-1,None]*t)
        np.testing.assert_allclose(resid[:,[0,-1]],0,atol=1e-10)
    else:
        raise ValueError(design)
    np.testing.assert_allclose(np.diff(resid,n=2),np.diff(diff,n=2),atol=1e-10)
    avg=(q+h)/2
    half=np.zeros_like(avg)
    half[:,offset:]=resid/2
    assert np.min(avg-abs(half))>0
    return avg+half,avg-half

# Use the exact original distance and halo draws. The integral of x/(1+x)^2
# gives the unmodified NFW enclosed mass in units of 4 pi rho_s r_s^3.
import json
import csv
parent=Path(sys.argv[1])
contract=json.loads((parent/"contract.json").read_text())
assert contract["candidate_order"][1]==s.name
arrays=np.load(parent/"draws.npz")
with open(parent/"inward.csv") as f:
    inward=list(csv.DictReader(f))
with open(sys.argv[6]) as f:
    baseline={(r["prior"],r["contrast"]):r for r in csv.DictReader(f) if r["rings"]=="6"}
def attenuated(x,t,order):
    a,w=np.polynomial.legendre.leggauss(order)
    y=x[...,None]*(1+a)/2
    return x/2*np.sum(w*y/(1+y)**2/(1+(y/t[...,None])**2),axis=-1)

def cases(p):
    def draw(key):
        return arrays[f"candidate1_{p}_{key}"][s.order[idx]]
    radius=draw("radius_kpc")
    c=draw("concentration")[:,None]
    mass=draw("halo_mass_msun")[:,None]
    G=4.30091727003628e-6
    r200=(G*mass/(100*(contract["h"]/10)**2))**(1/3)
    rs=r200/c
    x=np.minimum(radius/rs,c)
    f=lambda z:np.log1p(z)-z/(1+z)
    coeff=G*mass*(1-contract["omega_b"]/contract["omega_m"])/f(c)/radius
    g=sorted([r for r in inward if r["name"]==s.name and r["prior"]==p],key=lambda r:float(r["radius_arcsec"]))
    np.testing.assert_allclose([float(r["radius_arcsec"]) for r in g],s.radii)
    bar=radius*3.0856775814913673e13*np.array([float(r["g_baryon_m_s2"]) for r in g])
    q,h=[s.curves[p,k][idx] for k in ("qumond","nfw")]
    np.testing.assert_allclose(np.sqrt(bar+coeff*f(x)),h,rtol=1e-12)
    xmax=radius[:,[-1]]/rs
    np.testing.assert_array_equal(f(np.minimum(x,xmax)),f(x))
    np.testing.assert_allclose(attenuated(x,np.full_like(xmax,np.inf),64),f(x),rtol=1e-11)
    yield "original",q,h,np.ones(len(q))
    for scale in (2.,1.,.5):
        enclosed=attenuated(x,scale*xmax,64)
        np.testing.assert_allclose(enclosed,attenuated(x,scale*xmax,96),rtol=1e-10)
        assert np.all(enclosed<=f(x)) and np.all(np.diff(enclosed,axis=1)>=0)
        alt=np.sqrt(bar+coeff*enclosed)
        assert np.all(alt<=h)
        yield str(scale),q,alt,enclosed[:,-1]/f(x[:,-1])

idx=np.arange(2048,3072)
for p in m.PRIORS:
    for scale,q,h,ratio in cases(p):
        pair=q,h
        off=0
        full=None
        chol=np.linalg.cholesky(cov[6*off:,6*off:])
        for method in ("full","affine"):
            curves=transformed(pair,method,off)
            compressed=[]
            unsupported=[]
            for k,c in zip(("qumond","nfw"),curves):
                values=[]
                for i,v in zip(idx,c):
                    values.append(s.compress(v,i)[:,1:].ravel())
                    unsupported.append(m.streaming_curve(v,s.radii,s.field,s.dispersion[i],s.slope[i])[1])
                compressed.append(np.stack(values))
                if scale=="original" and method=="full":
                    np.testing.assert_allclose(compressed[-1],s.record[p][k][idx],atol=1e-11)
            diff=(compressed[0]-compressed[1])[:,6*off:]
            d=np.linalg.norm(solve_triangular(chol,diff.T,lower=True),axis=0)
            np.testing.assert_allclose(d*d,np.sum(diff*np.linalg.solve(cov[6*off:,6*off:],diff.T).T,axis=1),
                                       rtol=1e-8,atol=1e-10)
            assert np.isfinite(d).all()
            if method=="full": full=d
            vdiff=(curves[0]-curves[1])[:,off:]
            rows.append(dict(prior=p,taper_over_rmax=scale,outer_dark_mass_ratio=np.median(ratio),rings=6-off,contrast=method,draws=len(d),**stats(d),
                mean_known_pair_accuracy=ndtr(d/2).mean(),
                fraction_d_ge_3_29=np.mean(d>=3.29),
                median_ratio_to_full=np.median(d/full),
                median_rms_kms=np.median(np.sqrt((vdiff**2).mean(axis=1))),
                max_unsupported_flux=max(unsupported)))
            if scale=="original":
                for key in ("median_rms_kms","mean_known_pair_accuracy"):
                    np.testing.assert_allclose(rows[-1][key],float(baseline[p,method][key]),rtol=1e-10)
            print(p,scale,method,rows[-1]["median"],rows[-1]["mean_known_pair_accuracy"],flush=True)
m.write("taper.csv",rows)
