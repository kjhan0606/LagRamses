"""Minimum maximum error in the velocity scale for a nonincreasing spherical halo."""
import json
from pathlib import Path
import numpy as np

# G in kpc (km/s)^2 per solar mass. Match the ring and shell conversions.
G = 6.6743e-11*1.98847e30/(3.0856775814913673e19*1.e6)


def least_mass(volume, lower, declining=True):
    """Smallest nonnegative, increasing and optionally concave majorant on the knots."""
    x = np.r_[0.,volume]
    y = np.maximum.accumulate(np.r_[0.,lower])
    if not declining:
        return y[1:]
    # The broken line above every chord is the upper boundary of the convex hull.
    keep = []
    for j in range(len(x)):
        while len(keep)>1:
            a,b = keep[-2:]
            if (y[b]-y[a])*(x[j]-x[b]) > (y[j]-y[b])*(x[b]-x[a]):
                break
            keep.pop()
        keep.append(j)
    return np.interp(volume,x[keep],y[keep])


def fit(r, v, base2, declining=True):
    assert np.all(np.diff(r)>0) and r[0]>0 and v.shape==base2.shape and v.shape[1]==len(r)
    assert np.all(v>0) and np.isfinite(base2).all()
    x = r**3
    def trial(t):
        low = (np.maximum(0.,v-t)**2-base2)*r/G
        high = ((v+t)**2-base2)*r/G
        mass = least_mass(x,low.max(axis=0),declining)
        return mass, mass-high.min(axis=0)
    lo,hi = 0.,float(v.max()+np.sqrt(abs(base2).max()))
    assert trial(hi)[1].max()<=0.
    for _ in range(45):
        mid = (lo+hi)/2
        if trial(mid)[1].max()>0.:
            lo=mid
        else:
            hi=mid
    mass,excess=trial(hi)
    assert excess.max()<=0. and hi-lo<1e-9
    if lo>0.:
        assert trial(lo)[1].max()>0.
    dm = np.diff(mass,prepend=0.)
    rho = dm/np.diff(x,prepend=0.)*3/(4*np.pi)
    assert np.all(dm>=0.)
    if declining:
        assert np.max(np.diff(rho))<1e-5
    model = np.sqrt(base2 + G*mass/r)
    assert np.isfinite(model).all() and abs(model-v).max() <= hi+1e-10
    return dict(error_kms=hi,lo_kms=lo,fit_kms=model,delta_kms=model-v,mass_msun=mass,
                density_msun_kpc3=rho,active_kpc=r[np.max(abs(model-v),axis=0)>hi-1.e-7])


def test():
    # Constant density and a profile with a sharp density increase.
    x=np.array([1.,2.,4.,7.])
    np.testing.assert_allclose(least_mass(x,np.array([3.,4.,10.,9.])), [3.,16/3,10.,10.])
    np.testing.assert_allclose(least_mass(x,np.array([-1.,-2.,-3.,-4.])),0.)
    r=x**(1./3)
    v=10*r[None,:]
    assert fit(r,v,np.zeros_like(v))["error_kms"] < 1e-9
    v2 = np.vstack([v-1,v+1])
    np.testing.assert_allclose(fit(r,v2,np.zeros_like(v2))["error_kms"],1.,rtol=0,atol=1e-9)
    steep=v*r
    assert fit(r,steep,np.zeros_like(v))["error_kms"]>1.
    assert fit(r,steep,np.zeros_like(v),False)["error_kms"]<1e-9
    return True


def measure(row, rings, r):
    v = np.array([rings["speed_kms"]["disc_"+k] for k in ("one","pair")])
    mass = np.array([row["disc_"+k]["mass_msun"] for k in ("one","pair")])
    base2 = v*v - G*mass/r
    np.testing.assert_allclose(base2[0],base2[1],rtol=2e-6,atol=0)
    np.testing.assert_allclose(v[1]-v[0],row["qumond"]["delta_kms"],rtol=0,atol=1e-10)
    cases = {k:fit(r,v[i:i+1],base2[i:i+1]) for i,k in enumerate(("one","pair"))}
    cases["shared"] = fit(r,v,base2)
    cases["shared_positive"] = fit(r,v,base2,False)
    assert cases["shared"]["error_kms"]+1e-9 >= max(d["error_kms"] for d in cases.values())
    return cases


if __name__=="__main__":
    assert test()
    values = json.loads(Path("split.json").read_text())
    radii = np.array(values["radii_kpc"])
    runs = {}
    for fname in ("geometry.json","spacing.json"):
        ref = json.loads(Path(fname).read_text())
        np.testing.assert_array_equal(ref["radii_kpc"],radii)
        for run in ref["cases"]:
            key = run["id"].split("_")[-1]
            if key in runs:
                assert runs[key]==run
            runs[key]=run
    assert set(runs)==set(values["cases"])
    results={}
    for key,d in values["cases"].items():
        fits = measure(d,runs[key],radii)
        results[key]=fits
        print(key,*(f"{k}={v['error_kms']:.9f}" for k,v in fits.items()))
    Path("fits.json").write_text(json.dumps(dict(radii_kpc=radii,fits=results),
        indent=2,allow_nan=False,default=lambda a:a.tolist())+"\n")
