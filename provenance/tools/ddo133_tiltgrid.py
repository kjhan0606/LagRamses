"""Matched mesh and angular sampling changes of the DDO 133 velocity distances."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from ddo133_refine import OFF, CASES, ML, INCLINATION_DEG
from ddo133_response import SOURCES, R, COLUMNS, ALL, TYPES, read_rows, write_csv
from ddo133_scale import S0,D90
from ddo133_tiltfit import RESULTS, load_curves


def load(root,job):
    # Two meshes, five inclinations, 48 sources, 19 models, six radii.
    a = np.full((2,5,48,19,6),np.nan)
    a[0,::2] = load_curves(root,1753736)
    for n,(origin,pa) in enumerate(CASES):
        src = [(i,f"{ML.index(m)}_{l}_{g}") for i,(m,o,p,l,g) in enumerate(SOURCES)
               if (o,p)==(origin,pa)]
        with np.load(root/f"ddo133_velocity_1753559_{n}/products/speeds.npz") as z:
            for i,key in src:
                for j,mesh in enumerate(("base","fine")):
                    v = z[key+"_"+mesh+"_assigned"][ALL.index("point"),TYPES.index("mean")]
                    if j==0:
                        np.testing.assert_allclose(a[0,2,i],v,atol=1.e-10,rtol=1.e-11)
                    else:
                        a[j,2,i] = v
        for k,delta in enumerate(OFF):
            folder = root/f"ddo133_refine_{job}_{4*k+n}/products"
            rows = read_rows(folder/"coverage.csv")
            if len(rows)!=2 or any((r["origin"],int(r["pa"]),float(r["inc"]))!=
                    (origin,pa,INCLINATION_DEG+delta) or r["min_pairs"]!=r["possible"] for r in rows):
                raise ValueError("Inspect the new projected ring support")
            with np.load(folder/"curves.npz") as z:
                for i,key in src:
                    for j,mesh in enumerate(("base","fine")):
                        if j or abs(delta)==1:
                            a[j,2+delta,i] = z[mesh+"_"+key]
    if not np.isfinite(a).all() or a.min()<=0:
        raise ValueError("Incomplete grid")
    factor = np.sin(np.deg2rad(INCLINATION_DEG+np.arange(-2,3)))/S0
    return a*factor[None,:,None,None,None]


def distances(v,cols,w,shared):
    z = v@w.T
    diff = z[:,None,:,:1]-z[None,:,:,cols]
    norm = np.linalg.norm(diff,axis=-1)
    if shared:
        norm = norm[np.eye(len(v),dtype=bool)]
    return norm.reshape(-1,48,9).min(axis=0)


def run(root,job,out):
    a = load(root,job)
    old = read_rows(RESULTS/"ddo133_tiltfit_1753755/products/distances.csv")
    errs = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(t["radius_arcsec"]) for t in errs],R)
    s = np.array([float(t["err_Vc_kms"]) for t in errs])
    rows,details = [],[]
    for halo,cols in COLUMNS.items():
        for rho in (0.,.5,.9):
            c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
            w = np.linalg.inv(np.linalg.cholesky(c))
            for mode in ("shared","independent"):
                key = dict(halo=halo,rho=rho,mode=mode)
                d = {mesh+str(len(v[::step])):distances(v[::step],cols,w,mode=="shared")
                     for mesh,v in zip(("base","fine"),a) for step in (2,1)}
                ref = np.full((48,9),np.nan)
                for t in old:
                    if (t["halo"],float(t["rho"]),t["mode"])==(halo,rho,mode):
                        ref[int(t["source"]),int(t["offset"])] = float(t["reprojected"])
                np.testing.assert_allclose(ref,d["base3"],rtol=0.,atol=1.e-10)
                for mesh in ("base","fine"):
                    if np.any(d[mesh+"5"]>d[mesh+"3"]+1.e-11):
                        raise ValueError("Non-nested angle test")
                for i,j in np.ndindex(48,9):
                    details.append(dict(**key,source=i,offset=j,**{k:v[i,j] for k,v in d.items()}))
                for x,y in (("base3","base5"),("fine3","fine5"),("base3","fine3"),("base5","fine5")):
                    pre,post = d[x]>=D90,d[y]>=D90
                    change = abs(d[x]-d[y])
                    rows.append(dict(**key,before=x,after=y,n0=pre.sum(),n1=post.sum(),
                                     gained=(post&~pre).sum(),lost=(pre&~post).sum(),
                                     robust_count=np.logical_and.reduce([v>=D90 for v in d.values()]).sum(),
                                     min_recovery=ndtr(d[y].min()/2),max_change=change.max(),
                                     median_change=np.median(change)))
    out.mkdir()
    write_csv(out/"summary.csv",rows)
    write_csv(out/"pairs.csv",details)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
