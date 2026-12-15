"""Discrete inclination comparison with identical angles for the frozen-map control."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from ddo133_tilt import ANGLES, CASES, ML
from ddo133_scale import S0, D90
from ddo133_response import R, SOURCES, COLUMNS, read_rows, write_csv

RESULTS = Path("provenance/results")


def load_curves(root,job):
    table = []
    for n in range(4):
        folder = root/f"ddo133_tilt_{job}_{n}/products"
        coverage = read_rows(folder/"coverage.csv")
        if len(coverage)!=6 or any(r["min_pairs"]!=r["possible"] for r in coverage):
            raise ValueError("Incomplete paired coverage")
        with np.load(folder/"curves.npz") as z:
            table.append(dict(z))
    v = np.stack([[table[CASES.index((o,p))][f"{k}_{ML.index(m)}_{l}_{g}"]
                   for m,o,p,l,g in SOURCES] for k in range(3)])
    if v.shape!=(3,48,19,6):
        raise ValueError("Incomplete speed table")
    return v


def distances(v,cols,w,mode):
    a = v@w.T
    q,h = a[:,:,0],a[:,:,cols]
    diff = q[:,None,:,None,:]-h[None,:,:,:,:]
    d = np.linalg.norm(diff,axis=-1)
    if mode=="fixed":
        return d[1,1]
    if mode=="shared":
        return d[np.arange(3),np.arange(3)].min(axis=0)
    return d.min(axis=(0,1))


def run(root,job,out):
    v = load_curves(root,job)
    err = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(r["radius_arcsec"]) for r in err],R)
    s = np.array([float(r["err_Vc_kms"]) for r in err])
    prior = read_rows(RESULTS/"ddo133_scale_1753716/products/bounds.csv")
    fac = np.sin(np.deg2rad(ANGLES))[:,None,None,None]/S0
    rows,details = [],[]
    for family,cols in COLUMNS.items():
        for rho in (0.,.5,.9):
            c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
            w = np.linalg.inv(np.linalg.cholesky(c))
            prev = np.inf
            for mode in ("fixed","shared","independent"):
                frozen = distances(v[1:2]*fac,cols,w,mode)
                live = distances(v*fac,cols,w,mode)
                if np.any(live>prev+1.e-10):
                    raise ValueError("Nested geometry failure")
                prev = live
                ref, = [r for r in prior if r["mesh"]=="base" and r["halo"]==family and
                        r["mode"]=="matched" and float(r["rho"])==rho
                        and float(r["width"])==(0. if mode=="fixed" else 2.)]
                col = "shared_n90" if mode=="shared" else "n90"
                a,b = frozen>=D90,live>=D90
                if a.sum()<int(ref[col]) or (mode!="independent" and a.sum()!=int(ref[col])):
                    raise ValueError("Continuous reference inconsistent")
                key = dict(halo=family,rho=rho,mode=mode)
                rows.append(dict(**key,continuous=int(ref[col]),frozen=a.sum(),reprojected=b.sum(),
                                 gained=(b&~a).sum(),lost=(a&~b).sum(),minimum=ndtr(live.min()/2),
                                 median=ndtr(np.median(live)/2),max_change=abs(live-frozen).max()))
                for i,j in np.ndindex(live.shape):
                    details.append(dict(**key,source=i,offset=j,frozen=frozen[i,j],reprojected=live[i,j]))
    out.mkdir()
    write_csv(out/"summary.csv",rows)
    write_csv(out/"distances.csv",details)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
