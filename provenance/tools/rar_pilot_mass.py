"""Profile-free circular speed consistency for archived pilot ring curves."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from ngc2403_radial_contrast import HALO_CURVES, RESULTS, read_rings


def fit(radius, baryon, speed, scale, geometry=(1.,1.)):
    """Minimize max |delta V| / scale over ordered nonnegative halo masses."""
    r,b,v,s = (np.asarray(x,float) for x in (radius,baryon,speed,scale))
    if (r.ndim!=1 or not r.size or any(a.shape!=r.shape or not np.isfinite(a).all()
            for a in (r,b,v,s)) or np.any(np.diff(r)<=0) or r[0]<=0 or np.any(b<0)
            or np.any(v<0) or np.any(s<=0) or not 0<geometry[0]<=geometry[1]<np.inf):
        raise ValueError("Invalid rings or scales")
    # In catalogue coordinates h = R (V^2 - t Vbar^2) is a positive
    # constant times the physical G M. Apply one common t across all rings.
    i,j = np.triu_indices(len(r),1)
    i = np.r_[np.full(len(r),-1),i]
    j = np.r_[np.arange(len(r)),j]
    # The virtual inner ring with h=0 imposes nonnegative enclosed mass.
    a = np.r_[r*b**2,0.]
    coef = a[i]-a[j]

    def interval(e):
        low = np.r_[r*np.maximum(v-e*s,0.)**2,0.]
        rhs = low[i]-r[j]*(v[j]+e*s[j])**2
        pos,neg = coef>0,coef<0
        left = max(geometry[0],np.max(rhs[pos]/coef[pos],initial=-np.inf))
        right = min(geometry[1],np.min(rhs[neg]/coef[neg],initial=np.inf))
        if left>right or np.any(rhs[coef==0]>0):
            return None
        return float(left),float(right)

    lower,upper = 0.,float(np.max(abs(v-b*np.sqrt(geometry[0]))/s))+1.
    if interval(0.) is not None:
        upper = 0.
    else:
        for _ in range(64):
            mid = (lower+upper)/2
            if interval(mid) is None:
                lower = mid
            else:
                upper = mid
    bounds = interval(upper)
    t = sum(bounds)/2
    mass = np.maximum.accumulate(np.maximum(0.,r*(np.maximum(v-upper*s,0.)**2-t*b**2)))
    witness = np.sqrt(t*b**2+mass/r)
    actual = float(np.max(abs(witness-v)/s))
    if abs(actual-upper)>1.e-7:
        raise ValueError("Feasibility witness failed")
    # Pair of rings with the tightest lower versus upper mass constraint.
    low = np.r_[r*(np.maximum(v-upper*s,0.)**2-t*b**2),0.]
    high = r*((v+upper*s)**2-t*b**2)
    k = np.argmin(high[j]-low[i])
    # With independent nonnegative masses each ring can reach every
    # speed above sqrt(t)*b. The smallest t minimizes all floors together.
    relaxed = float(np.max(np.maximum(0.,np.sqrt(geometry[0])*b-v)/s))
    if relaxed>upper+1.e-7:
        raise ValueError("Inconsistent relaxed halo minimum")
    return dict(minimum=upper,geometry_interval=bounds,geometry_factor=t,
                independent_ring_minimum=relaxed,ordering_cost=max(0.,upper-relaxed),
                controlling_radii_kpc=None if upper==0 else
                [None if i[k]<0 else float(r[i[k]]),float(r[j[k]])],
                scaled_GM_kpc_kms2=mass.tolist(),fitted_speed_kms=witness.tolist(),
                feasible_at_unit_scale=interval(1.) is not None)


def profile(r,b,v,err,geometry=(1.,1.)):
    return dict(kms=fit(r,b,v,np.ones_like(r),geometry),
                quoted_error_units=fit(r,b,v,err,geometry))


def run():
    rings,digest = read_rings(HALO_CURVES)
    result = dict(hashes={"ngc2403_rings":digest},ngc2403=[],ngc7793={})
    factors = np.array([3.,3.32])/3.16*(np.sin(np.deg2rad([60.,66.]))/np.sin(np.deg2rad(63.)))**2
    for ml in (.29,.41,.5,.7):
        rows = np.sort(rings[rings["stellar_ml"]==ml],order="radius_kpc")
        r,b,v,s = [rows[k] for k in ("radius_kpc","vbar","vobs","sigma_vobs")]
        if len(r)!=64:
            raise ValueError("Missing NGC 2403 rings")
        if ml==.29:
            reference = np.stack((r,v,s))
        np.testing.assert_array_equal(np.stack((r,v,s)),reference)
        nfw = fit(r,b,rows["vnfw"],np.ones_like(r))
        if nfw["minimum"]>1.e-7:
            raise ValueError("Positive NFW control failed")
        result["ngc2403"].append(dict(stellar_ml=ml,radii_kpc=r.tolist(),
            observed=profile(r,b,v,s),observed_geometry_range=profile(r,b,v,s,factors),
            qumond_as_target=profile(r,b,rows["vqumond"],s),nfw_control_kms=nfw["minimum"]))
    def load(name,digest):
        raw = (RESULTS/name/"summary.json").read_bytes()
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError("Changed input "+name)
        result["hashes"][name] = digest
        return json.loads(raw)
    data = load("ngc7793_photometric_halo_20261203","a6d3c1ae3cdc05c7d69c92722493671641fa647f33880c062bbbb701fcb92717")
    ref = load("ngc7793_outer_holdout_20261203",data["inputs_sha256"]["outer_holdout"])
    h = ref["holdout"]
    r,b,q = data["outer_force_radii_kpc"],data["outer_compiled_baryonic_speed_km_s"],data["qumond"]["speed_km_s"]
    if (r!=h["force_radii_kpc"] or data["outer_angles_arcsec"]!=h["angles_arcsec"]
            or q!=ref["models"]["qumond"]["speed_km_s"] or len(r)!=5):
        raise ValueError("Inconsistent NGC 7793 crosswalk")
    for name in ("hi","halpha"):
        obs = h["observations"][name]
        s = obs["error_km_s"]
        result["ngc7793"][name] = dict(radii_kpc=r,observed=profile(r,b,obs["speed_km_s"],s),
                                       qumond_as_target=profile(r,b,q,s))
    return result


if __name__=="__main__":
    result = run()
    with Path(sys.argv[1]).open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
