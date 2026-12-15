"""Smallest common-vector discrepancy at fixed M/L with direct and dual verification."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from mhongoose_frames import NORMAL,means,input_fields,FOLDERS,RADII,write_csv


def optimize(field):
    scale = abs(field).max()
    h,c = means(field/scale)
    if np.min(h)<=0:
        raise ValueError("No strictly positive solution at every ray")
    n = np.broadcast_to(NORMAL,(*h.shape,2)).reshape(-1,2)
    # Minimize k with |n.A - c| <= k h in a common Cartesian frame.
    a = np.column_stack((np.vstack([n,-n]),-np.tile(h.ravel(),2)))
    b = np.r_[c.ravel(),-c.ravel()]
    opt = linprog([0.,0.,1.],A_ub=a,b_ub=b,bounds=[(None,None)]*3,method="highs",
                  options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
    if not opt.success or np.max(a@opt.x-b)>1e-9:
        raise ArithmeticError("Failed primal feasibility")
    dual = opt.ineqlin.marginals
    if max(dual)>1e-9:
        raise ArithmeticError("Dual sign")
    np.testing.assert_allclose(a.T@dual,[0.,0.,1.],atol=1e-9,rtol=0)
    np.testing.assert_allclose(dual@b,opt.x[2],atol=1e-9,rtol=0)
    vector = scale*opt.x[:2]
    if not 0<=opt.x[2]<1:
        raise ValueError("No finite strictly positive ratio")
    result = field.copy()
    result[:,:,0] += NORMAL@vector
    result[:,:,1] -= NORMAL@vector
    if np.min(result)<=0:
        raise ArithmeticError("Unexpected nonpositive force")
    dex = float(np.max(abs(np.log10(result[:,:,0]/result[:,:,1]))))
    np.testing.assert_allclose(dex,2*np.arctanh(opt.x[2])/np.log(10.),rtol=0,atol=1e-9)
    return dict(ax_ms2=vector[0],ay_ms2=vector[1],min_force_ms2=result.min(),
                optimum_dex=dex,primal_dual_gap_k=abs(dual@b-opt.x[2]))


def run(out):
    out.mkdir()
    synthetic = np.ones((2,3,2,11))
    synthetic[:,0,0] += .2
    synthetic[:,0,1] -= .2
    synthetic[:,2] = synthetic[:,0,::-1]
    np.testing.assert_allclose(optimize(synthetic)["optimum_dex"],np.log10(1.2/.8),atol=1.e-10)
    rows = []
    for mesh,tag in zip((256,512),FOLDERS["NGC7424"],strict=True):
        g,s,ok = input_fields("NGC7424",tag)
        for k in range(9):
            rings = slice(k,k+5,2)
            if not ok[:,rings].all():
                raise ArithmeticError("Incomplete coverage")
            for ml in (.5,.7):
                values = g[:,rings]+2*ml*s[:,rings]
                rows.append(dict(mesh=mesh,ml=ml,middle_arcsec=RADII[k+2],**optimize(values)))
    write_csv(out/"fixed.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]))
