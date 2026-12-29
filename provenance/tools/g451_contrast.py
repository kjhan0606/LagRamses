"""Measure a fixed radial contrast of two RAR residuals, without filling missing rings."""
import json
from pathlib import Path

import numpy as np


def difference(radius, inner, outer, gbar, field, valid=None):
    """D = mean Delta(outer) - mean Delta(inner), at explicit ring centres in kpc."""
    r, lo, hi = [np.asarray(x, float) for x in (radius,inner,outer)]
    for a in (r, lo, hi):
        if (a.ndim != 1 or len(a)<2 or not np.all(np.isfinite(a) & (a>0))
                or not np.all(np.diff(a)>0)):
            raise ValueError("Require increasing positive samples")
    if lo[-1] >= hi[0]:
        raise ValueError("Require disjoint ordered annuli")
    centres = np.r_[lo,hi]
    idx = np.searchsorted(r, centres)
    if np.any(idx==len(r)) or not np.array_equal(r[idx],centres):
        raise ValueError("Missing requested radius")
    x,y = [np.asarray(v,float) for v in (gbar,field)]
    mask = np.ones(len(r),dtype=bool) if valid is None else np.asarray(valid,bool)
    if x.shape!=r.shape or y.shape!=r.shape or mask.shape!=r.shape:
        raise ValueError("Mismatched radial arrays")
    good = mask & np.isfinite(x) & np.isfinite(y) & (x>0) & (y>0)
    bad = centres[~good[idx]]
    if len(bad):
        return dict(invalid_kpc=bad.tolist(),D_dex=None)
    x,y = x[idx],y[idx]
    log_ref = np.log10(x)-np.log10(-np.expm1(-np.sqrt(x/1.2e-10)))
    d = np.log10(y)-log_ref
    i,j = float(d[:len(lo)].mean()),float(d[len(lo):].mean())
    a,b = [float(np.mean(np.log10(t))) for t in (x[:len(lo)],x[len(lo):])]
    return dict(invalid_kpc=[],D_dex=j-i,inner_dex=i,outer_dex=j,
                log_gbar_inner=a,log_gbar_outer=b,lower_outer_gbar=b<a)


def paired(report, inner, outer):
    output = dict(inner_kpc=list(inner),outer_kpc=list(outer),aexp=report["aexp"],models={})
    for m in ("l","q"):
        host = report["models"][m]
        rings = host["rings"]
        profiles = output["models"][m] = dict(status=host["status"])
        if not rings:
            continue
        r = [v["radius_kpc"] for v in rings]
        valid = [not v["flags"] for v in rings]
        profiles["streaming_cut"] = {}
        for name in ("base","fine","wide"):
            x = [v["g_bar"][name] for v in rings]
            profiles["streaming_cut"][name] = {
                c:difference(r,inner,outer,x,[v[c] for v in rings],valid)
                for c in ("g_grav","g_rot")}
    return output


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pair",type=Path)
    for k in ("inner","outer"):
        parser.add_argument("--"+k,type=float,nargs="+",required=True)
    args = parser.parse_args()
    print(json.dumps(paired(json.loads(args.pair.read_text()),args.inner,args.outer),
                     indent=2,allow_nan=False))
