"""Exploratory spherical-radius cuts, using azimuthal means throughout."""
import json
from pathlib import Path
import numpy as np
from ngc2403_vertical import free_stellar_fit
from rar_zoom_spherical import fit


def compare(s, h, q, low, high, ml):
    if ml not in (.5,.7):
        raise ValueError("Expected either endpoint")
    excess = q - (low if ml == .5 else high)
    p = np.vstack((np.ones_like(s), h[:, None]/s))
    radii = np.broadcast_to(s, p.shape)
    def fixed(count):
        return fit(radii[:count].ravel(), p[:count].ravel(),
                   excess[:count].ravel())["min_component_error_m_s2"]
    mid, matched = fixed(1), fixed(len(p))
    free = free_stellar_fit(s,h,q,low,high)
    best = free["max_error_m_s2"]
    if mid > matched+1e-18 or best > matched+1e-18:
        raise ArithmeticError("Inconsistent nested models")
    return dict(count=len(s),first_kpc=float(s[0]),mid=mid,matched=matched,
                free=best,stellar_ml=free["stellar_ml"])


def run():
    data = [json.loads(Path(f"grids_ml{tag}.json").read_text()) for tag in ("05","07")]
    if [d["ml"] for d in data] != [.5,.7] or any(len(d["grids"])!=5 for d in data):
        raise ValueError("Unexpected grid scan")
    rows = []
    for pair in zip(*(d["grids"] for d in data),strict=True):
        a,b = pair
        keys = ("box_kpc","cell_kpc","heights_kpc","spherical_radii_kpc")
        if any(a[k]!=b[k] for k in keys):
            raise ValueError("Unmatched sampling")
        s,h = np.array(a["spherical_radii_kpc"]),np.array(a["heights_kpc"])
        grid = [a["box_kpc"],a["cell_kpc"]]
        means = [g["mean_midplane_and_vertical_m_s2"] for g in pair]
        low,high = [np.array(m["newtonian"]) for m in means]
        for d,m in zip(data,means,strict=True):
            reference, = [f for f in d["free_stellar_fits"]
                          if f["qumond_grid"]==grid==f["newtonian_grid"]]
            prev = np.full(3,np.inf)
            for cut in (0,2,4,8):
                keep = s>=cut
                result = compare(s[keep],h,np.array(m["qumond"])[:,keep],
                                 low[:,keep],high[:,keep],d["ml"])
                if cut==0 and abs(result["free"]-reference["max_error_m_s2"])>1e-18:
                    raise ArithmeticError("Full-domain check failed")
                now = np.array([result[k] for k in ("mid","matched","free")])
                if np.any(now>prev+1e-18):
                    raise ArithmeticError("Removing constraints increased the error")
                prev = now
                rows.append(dict(grid=grid,ml=d["ml"],cut_kpc=cut,**result))
    return rows


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
