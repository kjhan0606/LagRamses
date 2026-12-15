"""Least component tolerance admitting equal dark masses in two height bands."""
import json
from pathlib import Path

import numpy as np
from ngc2403_dark_layers import fraction
from ngc2403_oblate import kernel, solve


def allowed(axes,ratio,shell):
    # For each oblate component the cross section cannot increase with |z|.
    # Contrast is zero iff the boundary misses the open shell at all heights
    # 0 < |z| < 1 kpc, or the component is spherical.
    lo,hi = shell
    use = (ratio==1) | (axes<=lo) | (axes**2 >= hi**2+(ratio**-2-1))
    diff = fraction(axes,ratio,shell,(0,.5))-fraction(axes,ratio,shell,(.5,1.))
    if np.any(abs(diff[use])>1e-12) or np.any(diff[~use]<=0):
        raise ArithmeticError("Analytic mass selection failed")
    return use


def record(grid,shell,target,fit):
    values = dict(fit)
    ml = values.pop("ml")
    return dict(grid=grid,shell_kpc=shell,qumond_ml=target,newtonian_ml=ml,**values)


def run():
    data = [json.loads(Path(f"grids_ml{tag}.json").read_text()) for tag in ("05","07")]
    controls = json.loads(Path("reference.json").read_text())
    rows = []
    for a,b in zip(*(d["grids"] for d in data),strict=True):
        for key in ("box_kpc","cell_kpc","spherical_radii_kpc","heights_kpc"):
            if a[key]!=b[key]:
                raise ValueError("Mismatched grids")
        grid = [a["box_kpc"],a["cell_kpc"]]
        s,h = np.array(a["spherical_radii_kpc"]),np.array(a["heights_kpc"])
        means = [g["mean_midplane_and_vertical_m_s2"] for g in (a,b)]
        low,high = [np.array(m["newtonian"]) for m in means]
        axes = np.unique(np.r_[s,np.geomspace(.25,80.,40)])
        axes = np.unique(np.r_[axes,np.sqrt(axes[:-1]*axes[1:])])
        ratios = (1.,.8,.6,.4,.2,.1,.3,.15,.05)
        for shell in ([2,8],[8,16],[2,16]):
            blocks = []
            for r in ratios:
                blocks.append(kernel(s,h,axes[allowed(axes,r,shell)],r))
            for d,m in zip(data,means,strict=True):
                fit = solve(np.array(m["qumond"]),low,high,np.hstack(blocks))
                refs = [v for v in controls if v["grid"]==grid and v["extended"]
                        and v["ml"]==d["ml"] and v["shell_kpc"]==shell]
                if len(refs)!=3:
                    raise ValueError("Missing controls")
                for ref in refs:
                    if (ref["difference"]["minimum_msun"]<100.) != (
                            fit["error_m_s2"]<=ref["tolerance_m_s2"]+1.e-18):
                        raise ArithmeticError("Mass and force extrema disagree")
                rows.append(record(grid,shell,d["ml"],fit))
    if len(rows)!=30:
        raise ValueError("Missing fits")
    return rows


if __name__=="__main__":
    print(json.dumps(run(),allow_nan=False))
