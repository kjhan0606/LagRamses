"""Fit nonnegative mixtures of uniform coaxial spheroids to FR02 mean forces."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import elliprd


def kernel(s, heights, axes, ratio):
    """Equatorial inward and off-plane restoring forces per GM/a²."""
    s,h,a = [np.asarray(v,float) for v in (s,heights,axes)]
    if (any(v.ndim!=1 or not len(v) or not np.isfinite(v).all() or min(v)<=0
            for v in (s,h,a)) or max(h)>=min(s) or not 0<ratio<=1):
        raise ValueError("Invalid spheroid geometry")
    # Exterior lower limit solves R²/(1+u) + z²/(q²+u) = 1, in units of a.
    z = np.broadcast_to(np.r_[0.,h][:,None],(1+len(h),len(s))).reshape(-1,1)
    R = np.sqrt(np.tile(s,len(h)+1)[:,None]**2-z**2)/a
    z = z/a
    q2 = ratio**2
    u = np.maximum(0.,.5*(R**2+z**2-1-q2+np.hypot(R**2-z**2-1+q2,2*R*z)))
    x,w = 1+u,q2+u
    # RD(x,y,z) = 3/2 integral dt / [(t+z) sqrt((t+x)(t+y)(t+z))].
    n = len(s)
    return np.vstack((R[:n]*elliprd(x[:n],w[:n],x[:n]),
                      z[n:]*elliprd(x[n:],x[n:],w[n:])))


def solve(q, low, high, basis):
    scale = float(np.max(np.abs([q,low,high])))
    if not np.isfinite(scale) or scale<=0:
        raise ValueError("Invalid force scale")
    design = np.column_stack(((high-low).ravel()/scale,basis))
    rhs = (q-low).ravel()/scale
    signed = np.vstack((design,-design))
    result = linprog(np.r_[np.zeros(design.shape[1]),1.],
                     A_ub=np.column_stack((signed,-np.ones(len(signed)))),
                     b_ub=np.r_[rhs,-rhs],bounds=[(0,1)]+[(0,None)]*design.shape[1],
                     method="highs",options={"primal_feasibility_tolerance":1e-9,
                                              "dual_feasibility_tolerance":1e-9})
    if not result.success:
        raise ArithmeticError(result.message)
    x = result.x[:-1]
    residual = (rhs-design@x).reshape(q.shape)
    error = np.max(np.abs(residual))
    if min(x)<-1e-9 or x[0]>1+1e-9 or abs(error-result.fun)>1e-8:
        raise ArithmeticError("Invalid fit")
    return dict(error_m_s2=float(error*scale),ml=float(.5+.2*x[0]),
                weights_m_s2=(scale*x[1:]).tolist(),residual_m_s2=(scale*residual).tolist())


def run():
    data = [json.loads(Path(f"grids_ml{tag}.json").read_text()) for tag in ("05","07")]
    controls = json.loads(Path("reference.json").read_text())
    rows = []
    for a,b in zip(*(d["grids"] for d in data),strict=True):
        if any(a[k]!=b[k] for k in ("box_kpc","cell_kpc","heights_kpc","spherical_radii_kpc")):
            raise ValueError("Mismatched grids")
        grid = [a["box_kpc"],a["cell_kpc"]]
        s,h = np.array(a["spherical_radii_kpc"]),np.array(a["heights_kpc"])
        means = [g["mean_midplane_and_vertical_m_s2"] for g in (a,b)]
        for cut in (0,8):
            keep = s>=cut
            low,high = [np.array(m["newtonian"])[:,keep] for m in means]
            # Retain inner spheroids even when fitting outer rings only.
            axes = np.unique(np.r_[s,np.geomspace(.25,80.,40)])
            ratios = (1.,.8,.6,.4,.2,.1)
            blocks = [kernel(s[keep],h,axes,r) for r in ratios]
            for d,m in zip(data,means,strict=True):
                q = np.array(m["qumond"])[:,keep]
                ref, = [v for v in controls if v["ml"]==d["ml"] and
                        v["grid"]==grid and v["cut_kpc"]==cut]
                fits = []
                for n,r in enumerate(ratios,1):
                    fit = solve(q,low,high,np.hstack(blocks[:n]))
                    if n==1 and abs(fit["error_m_s2"]-ref["free"])>1e-18:
                        raise ArithmeticError("Spherical mismatch")
                    if fits and fit["error_m_s2"]>fits[-1]["error_m_s2"]+1e-18:
                        raise ArithmeticError("Nested fit mismatch")
                    fits.append(dict(min_axis_ratio=r,**fit))
                rows.append(dict(grid=grid,cut_kpc=cut,ml=d["ml"],axes_kpc=axes.tolist(),
                                 ratios=ratios,fits=fits))
    if len(rows)!=20:
        raise ValueError("Incomplete scan")
    return rows


if __name__=="__main__":
    print(json.dumps(run(),allow_nan=False))
