"""Exhibit the rings limiting spherical fits and check by a shell-density LP."""
import hashlib
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

root=Path(__file__).resolve().parents[1]/"results"


def certificate(r,v,err,b,scale,k):
    # Units of mass are kpc (km/s)^2 / G. b is the squared baryon speed.
    # Each inequality is a*s >= d at a common geometric scale s.
    x=np.r_[0,r**3]
    lo=np.r_[0,r*np.maximum(v-k*err,0)**2]
    hi=np.r_[0,r*(v+k*err)**2]
    bar=np.r_[0,r*b]
    i,j,h=np.array(list(combinations(range(len(x)),3)),dtype=int).reshape(-1,3).T
    q,p=np.tril_indices(len(x),-1)
    ratio=(x[j]-x[i])/(x[h]-x[i])
    def gaps(upper,lower):
        return np.r_[upper[q]-lower[p],upper[j]-(1-ratio)*lower[i]-ratio*lower[h]]
    a=gaps(hi,lo)
    d=gaps(bar,bar)
    ids=np.vstack((np.column_stack((p,q,q)),np.column_stack((i,j,h))))
    def report(m):
        return dict(a=float(a[m]),d=float(d[m]),
                    radii=[float(r[t-1]) for t in np.unique(ids[m]) if t])
    bad=np.flatnonzero((a==0)&(d>0))
    if len(bad):
        return [report(bad[0])]
    low,high=scale
    proof=[]
    for sign in (1,-1):
        subset=np.flatnonzero(sign*a>0)
        if not len(subset):
            continue
        m=subset[np.argmax(sign*d[subset]/a[subset])]
        edge=d[m]/a[m]
        if sign==1 and edge>low:
            low=edge
            proof.append(report(m))
        if sign==-1 and edge<high:
            high=edge
            proof.append(report(m))
    return proof if low>high else []


def feasible(r,v,err,b,scale,k):
    # Independent primal LP in nonnegative uniform-ball masses. Normalize
    # each row by r*v^2. Every decreasing step density is such a mixture.
    f=np.minimum((r[:,None]/r)**3,1.)*(r*v**2)[None,:]/(r*v**2)[:,None]
    low=(np.maximum(v-k*err,0)/v)**2
    high=((v+k*err)/v)**2
    mat=np.vstack([np.c_[f,-high],np.c_[-f,low]])
    rhs=np.r_[-b/v**2,b/v**2]
    res=linprog(np.zeros(len(r)+1),A_ub=mat,b_ub=rhs,bounds=[(0,None)]*len(r)+[scale],
                method="highs",options={"primal_feasibility_tolerance":1e-10})
    if res.status not in (0,2):
        raise ArithmeticError(res.message)
    if res.status==0 and np.max(mat@res.x-rhs)>2e-9:
        raise ArithmeticError("LP residual")
    return res.status==0


def run():
    table=root/"ngc2403_external_halo_1324385/rings.csv"
    if hashlib.sha256(table.read_bytes()).hexdigest()!="5aa666ca0adbbf86e5555e28ca71de2e3830fa1421f56d7d87eddbfbb55e56ec":
        raise ValueError("Unexpected ring table")
    rows=np.genfromtxt(table,delimiter=",",names=True)
    archive=json.loads((root/"ngc2403_excess_1748438/excess.json").read_text())
    out=[]
    eps=1.e-5
    for model in archive["all_rings"]:
        t=rows[rows["stellar_ml"]==model["ml"]]
        r,err,b=t["radius_kpc"],t["sigma_vobs"],t["vbar"]**2
        np.testing.assert_array_equal(r,archive["radii_kpc"])
        if len(r)!=64 or not np.all(np.diff(r)>0):
            raise ValueError("Radial coverage")
        for target,key,scale in (("observed","vobs",archive["geometry"]),("qumond","vqumond",[1.,1.])):
            v=t[key]
            k=model["density_vs_"+target]["min_error_multiplier"]
            if not k>eps:
                raise ValueError("Threshold at zero")
            proof=certificate(r,v,err,b,scale,k-eps)
            keep=np.isin(r,[x for p in proof for x in p["radii"]])
            if not 0<keep.sum()<=3*len(proof)<=6:
                raise ArithmeticError("No small witness")
            for mask in (keep,np.full(len(r),True)):
                data=[x[mask] for x in (r,v,err,b)]
                for side in (-1,1):
                    bound=k+side*eps
                    excluded=certificate(*data,scale,bound)
                    if bool(excluded)!=(side==-1) or feasible(*data,scale,bound)!=(side==1):
                        raise ArithmeticError(f"LP disagreement {target} {model['ml']} {side} {keep}")
            out.append(dict(ml=model["ml"],target=target,k=k,bracket_half_width=eps,
                            witness_kpc=r[keep].tolist(),bounds=proof))
    if len(out)!=8:
        raise ValueError("Missing pilot case")
    Path("paper3.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
