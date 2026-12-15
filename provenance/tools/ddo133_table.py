"""Cross-check DDO 133 table entries with direct six-parameter bounded fits."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import lsq_linear
from scipy.special import ndtri
from ddo133_response import R, SOURCES, COLUMNS, ALL, data, read_rows, write_csv


def direct(y,c,modes,limit):
    # Include intercept and slope directly in the linear system.
    a = np.column_stack([np.ones(6),np.log(R/R[0]),*modes])
    upper = np.array([np.inf,np.inf,5.,5.,limit,limit])
    keep = upper>0
    l = np.linalg.cholesky(c)
    design = np.linalg.solve(l,a[:,keep])
    target = np.linalg.solve(l,y)
    fit = lsq_linear(design,target,bounds=(-upper[keep],upper[keep]),method="bvls",tol=1.e-12)
    if not fit.success or fit.optimality>1.e-8:
        raise ArithmeticError("Unverified fit")
    return np.linalg.norm(fit.fun)


def run(root,job,out):
    out.mkdir()
    fields,_ = data(root,job)
    v = fields["fine","assigned"][:,ALL.index("natural"),0]
    folder = Path("provenance/results/ddo133_covariance_1753663/products")
    records = read_rows(folder/"kernels.csv")
    rows = []
    for ref in read_rows(folder/"summary.csv"):
        limit = float(ref["bound"])
        if (ref["mesh"],ref["beam"])!=("fine","natural") or ref["noise"]=="iid" and limit!=5:
            continue
        values = []
        for i,(_,o,p,_,_) in enumerate(SOURCES):
            k = [r for r in records if (r["origin"],int(r["pa"]),r["beam"])==(o,p,"natural")]
            np.testing.assert_array_equal([float(r["ring"]) for r in k],R)
            c = np.array([[float(r[f"rho{int(x)}"]) for x in R] for r in k])
            if ref["noise"]=="iid":
                c = np.eye(6)
            m = [[float(r[name]) for r in k] for name in ("core","shell","cos3","sin3")]
            for h,curve in enumerate(v[i,COLUMNS[ref["halo"]]]):
                values.append((direct(curve-v[i,0],c,m,limit),i,h))
        d,i,h = min(values)
        if len(values)!=432 or (i,h)!=(int(ref["source"]),int(ref["offset"])):
            raise ValueError("Closest pair differs")
        s = d/(2*ndtri(.9))
        error = abs(s-float(ref["s90"]))
        if error>1.e-10:
            raise ValueError("Threshold differs")
        rows.append(dict(halo=ref["halo"],noise=ref["noise"],limit=limit,pairs=len(values),
                         source=i,offset=h,distance=d,s90=s,error=error))
    if len(rows)!=10:
        raise ValueError("Incomplete table")
    write_csv(out/"verified.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
