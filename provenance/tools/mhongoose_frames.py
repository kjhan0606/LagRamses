"""Velocity-blind opposite-ray bounds allowing unknown uniform frame acceleration."""
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.optimize import linprog

from ddo52_fixed_field import write_csv
from eso_pair_sources import CONFIGS, RADII, RAYS


RESULTS = Path(__file__).resolve().parents[1]/"results"
FOLDERS = {
    "ESO300-014": ("eso_pair_ml_1751907","eso_pair_fine_1751940"),
    "ESO302-014": ("eso_pair_ml_1751907","eso_pair_fine_1751940"),
    "NGC7424": ("mhongoose_ngc7424_1752108","mhongoose_fine_1752133"),
}
ANGLE = 2*np.pi*RAYS[0]/64
NORMAL = np.column_stack((np.cos(ANGLE),np.sin(ANGLE)))
# Dimensionless force after dividing by a common maximum over both basis fields.
EPS = 1.e-11


def means(field):
    """Shape (map, radius, side, ray). A positive shift adds to the first side."""
    plus,minus = field[:,:,0],field[:,:,1]
    return (plus+minus)/2,(minus-plus)/2


def constraints(field,k):
    h,c = means(field)
    # Intersect [c-kh,c+kh] over radii at fixed map and angle.
    # For every ordered pair of radii the upper end at j must reach the lower at i.
    differences = (c+k*h)[:,None,:,:]-(c-k*h)[:,:,None,:]
    return np.r_[h.ravel(),differences.ravel()]


def allowed(g,s,k,low,high):
    """The compactified acceleration is (1-t)*G + t*S, with S at M/L=0.5."""
    a = constraints(g,k)+EPS
    b = constraints(s,k)+EPS-a
    pos,neg = b>0,b<0
    left = np.max(-a[pos]/b[pos],initial=float(low))
    right = np.min(-a[neg]/b[neg],initial=float(high))
    if (a[b==0]<0).any() or left>right:
        return None
    return left,right


def threshold(dex):
    return np.tanh(.5*np.log(10.)*dex)


def bound(g,s,low,high):
    # Relax H>0 to H>=0 and permit both pure endpoints. Return the rejected
    # end of the bracket. When k=1 fails even nonnegative forces cannot match.
    if allowed(g,s,1.,low,high) is None:
        return None
    a,b = 0.,1.
    for _ in range(48):
        k = (a+b)/2
        if allowed(g,s,k,low,high) is None:
            a = k
        else:
            b = k
    return 2*np.arctanh(a)/np.log(10.)


def cartesian(g,s,k,low,high,*,common=False,witness=None):
    """Force strictly positive masses and half-sums where possible."""
    maps = 1 if common else len(g)
    h,c = means(g)
    hs,cs = means(s)
    a,b = [],[]
    # At a pure endpoint a feasible solution may coexist with a physical
    # interior one. Maximize the minimum of H, t and 1-t, not just H.
    for sign,rhs in ((-1.,0.),(1.,1.)):
        r = np.zeros(2+2*maps)
        r[0],r[-1] = sign,1.
        a.append(r)
        b.append(rhs)
    for m,i,j in np.ndindex(h.shape):
        index = 0 if common else m
        for sign in (-1,1):
            # sign*(a_vec.n-c) <= k*h
            r = np.zeros(2+2*maps)
            r[0] = sign*(c[m,i,j]-cs[m,i,j])+k*(h[m,i,j]-hs[m,i,j])
            r[1+2*index:3+2*index] = sign*NORMAL[j]
            a.append(r)
            b.append(k*h[m,i,j]+sign*c[m,i,j])
        r = np.zeros(2+2*maps)
        r[0] = h[m,i,j]-hs[m,i,j]
        r[-1] = 1.
        a.append(r)
        b.append(h[m,i,j])
    a,b = np.array(a),np.array(b)
    result = linprog(np.r_[np.zeros(1+2*maps),-1.],A_ub=a,b_ub=b,
                     bounds=[(low,high)]+[(None,None)]*(2*maps)+[(0,None)],
                     method="highs",options={"primal_feasibility_tolerance":1e-10,
                                              "dual_feasibility_tolerance":1e-10})
    if result.status==2:
        return "infeasible"
    if not result.success or np.max(a@result.x-b)>1.e-8:
        raise ArithmeticError("Unresolved uniform shift program")
    t = result.x[0]
    f = (1-t)*g+t*s
    shift = result.x[1:-1].reshape(maps,2)@NORMAL.T
    f[:,:,0] += shift[:,None,:]
    f[:,:,1] -= shift[:,None,:]
    hh,cc = means(f)
    if np.max(abs(cc)-k*hh)>1.e-8 or np.min(hh)<-1.e-8:
        raise ArithmeticError("Witness fails the signed pair inequalities")
    if not (1e-9<t<1-1e-9 and np.min(f)>1e-9):
        return "boundary"
    if witness is not None:
        witness["t"] = t
        witness["vectors"] = result.x[1:-1].reshape(maps,2)
    return "feasible"


def check(g,s,lo,hi):
    if g.shape!=s.shape or g.shape[1:]!=(3,2,11) or not np.isfinite([g,s]).all():
        raise ValueError("Need three rings of eleven finite pairs")
    scale = np.max(np.abs([g,s]))
    if scale<=0:
        raise ValueError("Missing field scale")
    g,s = g/scale,s/scale
    row = dict(lower_bound_dex=bound(g,s,lo,hi))
    for d,key in ((.03,"003"),(.05,"005")):
        k = threshold(d)
        candidate = allowed(g,s,k,lo,hi)
        row["arbitrary_"+key] = candidate is not None
        row["uniform_"+key] = ("excluded_by_relaxation" if candidate is None
                                else cartesian(g,s,k,lo,hi))
        witness = {}
        row["common_"+key] = ("excluded_by_relaxation" if candidate is None
                               else cartesian(g,s,k,lo,hi,common=True,witness=witness))
        for field in ("ml_","ax_ms2_","ay_ms2_","actual_dex_"):
            row[field+key] = None
        if witness:
            t = witness["t"]
            ml = .5*t/(1.-t)
            vector = scale*witness["vectors"][0]/(1.-t)
            both = scale*(g+2*ml*s)
            both[:,:,0] += NORMAL@vector
            both[:,:,1] -= NORMAL@vector
            if np.min(both)<=0 or not np.isfinite(both).all():
                raise ArithmeticError("Nonpositive unscaled witness")
            mismatch = np.max(abs(np.log10(both[:,:,0]/both[:,:,1])))
            if not np.isfinite(mismatch) or mismatch>d+1e-8 or row["uniform_"+key]!="feasible":
                raise ArithmeticError("Common acceleration fails independent replay")
            row["ml_"+key] = ml
            row["ax_ms2_"+key],row["ay_ms2_"+key] = vector
            row["actual_dex_"+key] = mismatch
    return row

def input_fields(label,tag):
    folder = RESULTS/tag/"products"
    if label=="NGC7424":
        folder = folder/"linear"
    with np.load(folder/"components.npz") as data:
        def stack(kind):
            return np.stack([data[f"{label}_p3_{m}_{kind}"] for m in CONFIGS])
        g,s,ok = [stack(q) for q in ("gas","stars","paired")]
    if g.shape!=(2,2,len(RADII),2,11) or s.shape!=g.shape or ok.shape!=(2,len(RADII),11):
        raise ValueError("Unexpected response table")
    # A uniform translation of frame cannot alter the sum at an opposing pair,
    # or change the shift from ring to ring. Test the archived two frames.
    for values in (g,s):
        change = values[:,1]-values[:,0]
        np.testing.assert_allclose(change[:,:,0],-change[:,:,1],rtol=1e-9,atol=1e-23)
        np.testing.assert_allclose(change,np.broadcast_to(change[:,:1],change.shape),atol=1e-23,rtol=1e-9)
    return g[:,0],s[:,0],ok


def run(output):
    output.mkdir()
    records,summary = [],[]
    for label,tags in FOLDERS.items():
        for mesh,tag in zip((256,512),tags,strict=True):
            g,s,ok = input_fields(label,tag)
            for j,cfg in enumerate((*CONFIGS,"both")):
                maps = slice(j,j+1) if j<2 else slice(2)
                for group,lo,hi in (("all",0.,1.),("restricted",.3/.8,.7/1.2)):
                    key = dict(galaxy=label,mesh=mesh,map=cfg,range_ml=group)
                    rows = []
                    for k in range(9):
                        rings = slice(k,k+5,2)
                        if not ok[maps,rings].all():
                            continue
                        outcome = check(g[maps,rings],s[maps,rings],lo,hi)
                        rows.append(dict(**key,middle_arcsec=int(RADII[k+2]),**outcome))
                    records.extend(rows)
                    best = min(((r["lower_bound_dex"],r["middle_arcsec"]) for r in rows
                                if r["lower_bound_dex"] is not None),default=(None,None))
                    counts = {}
                    for suffix in ("003","005"):
                        counts["arbitrary_"+suffix] = sum(r["arbitrary_"+suffix] for r in rows)
                        counts["uniform_"+suffix] = sum(r["uniform_"+suffix]=="feasible" for r in rows)
                        counts["boundary_"+suffix] = sum(r["uniform_"+suffix]=="boundary" for r in rows)
                        counts["common_"+suffix] = sum(r["common_"+suffix]=="feasible" for r in rows)
                    if group=="restricted":
                        prior = {r["middle_arcsec"]:r for r in records if
                                 r["galaxy"]==label and r["mesh"]==mesh and
                                 r["map"]==cfg and r["range_ml"]=="all"}
                        for r in rows:
                            for flag in ("common_003","common_005","uniform_003","uniform_005"):
                                if r[flag]=="feasible" and prior[r["middle_arcsec"]][flag]!="feasible":
                                    raise ArithmeticError("Nested stellar intervals disagree")
                    summary.append(dict(**key,covered=len(rows),min_bound_dex=best[0],
                                        middle_arcsec=best[1],**counts))
    write_csv(output/"triplets.csv",records)
    write_csv(output/"summary.csv",summary)


if __name__=="__main__":
    run(Path(sys.argv[1]))
