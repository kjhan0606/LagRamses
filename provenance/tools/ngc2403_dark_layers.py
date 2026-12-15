"""Minimum dark mass and vertical mass contrast in equal-volume spherical bands."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from ngc2403_oblate import kernel

UNIT = 1.e-11  # m/s^2
MASS = UNIT*3.0856775814913673e19**2/1.3271244e20/1.e9  # billion solar masses


def fraction(axes, ratio, shell, layer):
    """Fraction of one uniform spheroid inside s in shell, |z| in layer."""
    a = np.asarray(axes,float)
    lo,hi = shell
    z0,z1 = layer
    if not (0<ratio<=1 and 0<=z0<z1<=lo<hi and np.all(a>0)):
        raise ValueError("Invalid spherical band")
    k = ratio**-2-1
    def cap(s):
        # Both signs of z. Cross section outside s is pi [a²-s²-k z²]+.
        b = np.maximum(0.,a*a-s*s)
        top = z1 if k==0 else np.clip(np.sqrt(b/k),z0,z1)
        return b*(top-z0)-k*(top**3-z0**3)/3
    return 1.5*(cap(lo)-cap(hi))/(ratio*a**3)


def minimum(design,rhs,tolerance,mass):
    c = np.r_[0.,mass]
    A = np.vstack([design,-design])
    b = np.r_[rhs,-rhs]+tolerance
    result = linprog(c,A_ub=A,b_ub=b,bounds=[(0,1)]+[(0,None)]*len(mass),
                     method="highs",options=dict(primal_feasibility_tolerance=1e-9,
                                                 dual_feasibility_tolerance=1e-9))
    if not result.success:
        raise ArithmeticError(result.message)
    x = result.x
    y = result.ineqlin.marginals
    upper = result.upper.marginals[0]
    dual = b@y+upper
    err = np.max(abs(design@x-rhs))
    if (min(x)<-1e-8 or x[0]>1+1e-8 or err>tolerance+1e-8 or
            max(y.max(),upper)>1e-8 or np.max(A.T@y+np.r_[upper,np.zeros(len(mass))]-c)>1e-8
            or abs(c@x-dual)>1e-7):
        raise ArithmeticError("Primal or dual check failed")
    return dict(minimum_msun=float(c@x*1.e9),dual_msun=float(dual*1.e9),
                ml=float(.5+.2*x[0]),error_m_s2=float(err*UNIT))


def run():
    data = [json.loads(Path(f"grids_ml{tag}.json").read_text()) for tag in ("05","07")]
    rows = []
    for a,b in zip(*(d["grids"] for d in data),strict=True):
        if any(a[k]!=b[k] for k in ("box_kpc","cell_kpc","heights_kpc","spherical_radii_kpc")):
            raise ValueError("Mismatched sampling")
        grid = [a["box_kpc"],a["cell_kpc"]]
        s,h = np.array(a["spherical_radii_kpc"]),np.array(a["heights_kpc"])
        if len(s)!=64 or h.tolist()!=[.5,1.]:
            raise ValueError("Unexpected radii or heights")
        means = [g["mean_midplane_and_vertical_m_s2"] for g in (a,b)]
        low,high = [np.array(m["newtonian"]).ravel()/UNIT for m in means]
        for extended in (False,True):
            axes = np.unique(np.r_[s,np.geomspace(.25,80.,40)])
            ratios = (1.,.8,.6,.4,.2,.1)
            if extended:
                axes = np.unique(np.r_[axes,np.sqrt(axes[:-1]*axes[1:])])
                ratios += (.3,.15,.05)
            design = np.column_stack([high-low]+[kernel(s,h,axes,r) for r in ratios])
            for shell in ((2,8),(8,16),(2,16)):
                def mass(layer):
                    return np.concatenate([MASS*axes**2*fraction(axes,r,shell,layer) for r in ratios])
                near = mass((0.,.5))
                difference = near-mass((.5,1.))
                if difference.min() < -1e-10:
                    raise ArithmeticError("Unexpected vertical density increase")
                for d,m in zip(data,means,strict=True):
                    rhs = np.array(m["qumond"]).ravel()/UNIT-low
                    for tol in (.4,.8,1.2):
                        rows.append(dict(grid=grid,ml=d["ml"],extended=extended,shell_kpc=shell,
                                         tolerance_m_s2=tol*UNIT,
                                         near=minimum(design,rhs,tol,near),
                                         difference=minimum(design,rhs,tol,np.maximum(0.,difference))))
    if len(rows)!=180:
        raise ValueError("Incomplete scan")
    return rows


if __name__=="__main__":
    print(json.dumps(run(),allow_nan=False,indent=2))
