"""Six-ring DDO 133 velocity contrasts after removing two interior motions."""
from pathlib import Path
import sys
import numpy as np
from ddo133_response import data, ALL, R, SOURCES, COLUMNS, MESHES, write_csv

LIMITS = (0.,1.,5.,10.,np.inf)


def detrend(y):
    x = np.log(R/R[0])
    x -= x.mean()
    return y-y.mean(axis=-1,keepdims=True)-(y@x)[...,None]*x/(x@x)


def profile(y, responses):
    """Exact box least squares in two dimensions. Input rows are independent cases."""
    z = detrend(y)
    b = detrend(responses)
    u,s,v = np.linalg.svd(b,full_matrices=True)
    if s[-1]<1.e-10*s[0] or s[0]<=0:
        raise ValueError("Unresolved annular responses")
    weights = -(z@v[:2].T/s)@u.T
    check = z+weights@b
    np.testing.assert_allclose(check@b.T,0.,atol=1.e-11)
    np.testing.assert_allclose(check,detrend(y+weights@responses),atol=1.e-10)
    last = np.full(len(y),np.inf)
    for limit in LIMITS:
        best = weights.copy()
        if np.isfinite(limit):
            # Interior solution when feasible, otherwise search all four edges.
            candidates = [np.clip(weights,-limit,limit)]
            for j in (0,1):
                for value in (-limit,limit):
                    w = np.empty_like(weights)
                    w[:,j] = value
                    a = b[1-j]
                    w[:,1-j] = np.clip(-((z+value*b[j])@a)/(a@a),-limit,limit)
                    candidates.append(w)
            pool = np.stack(candidates)
            best = pool[np.linalg.norm(z+pool@b,axis=-1).argmin(axis=0),np.arange(len(y))]
        residual = z+best@b
        norm = np.linalg.norm(residual,axis=-1)
        if (norm>last+1.e-10).any():
            raise ValueError("Nested fit became worse")
        last = norm
        yield limit,best,residual,s[0]/s[1]


def run(root,job,out):
    fields,rows = data(root,job)
    lookup = {(r["origin"],int(r["pa"]),r["beam"],float(r["cut_kpc"]),float(r["ring"])):
              float(r["inner_response"]) for r in rows}
    out.mkdir()
    summary, detail = [],[]
    for beam in ("robust","natural","extra"):
        for family,cols in COLUMNS.items():
            results = {lim:[] for lim in LIMITS}
            for i,(ml,o,p,light,gas) in enumerate(SOURCES):
                l = np.array([[lookup[o,p,beam,cut,r] for r in R] for cut in (1.78,1.85)])
                l[1] -= l[0]
                speeds = np.stack([fields[m,"assigned"][i,ALL.index(beam),0] for m in MESHES])
                delta = speeds[:,:1]-speeds[:,cols]
                for lim,amp,res,cond in profile(delta.reshape(-1,6),l):
                    results[lim].append((amp.reshape(3,9,2),res.reshape(3,9,6),cond))
            for limit,items in results.items():
                a,d,c = [np.stack(v) for v in zip(*items)]
                norm = np.linalg.norm(d,axis=-1)
                f,b,w = [list(MESHES).index(m) for m in ("fine","base","wide")]
                for k,mesh in enumerate(MESHES):
                    i,h = np.unravel_index(norm[:,k].argmin(),(48,9))
                    key = dict(beam=beam,halo=family,limit=limit,mesh=mesh)
                    # Transfer the same fitted interior velocities to the comparison grids.
                    # The geometric operator cancels in these differences.
                    row = dict(**key,source=i,offset=h,core=a[i,k,h,0],shell=a[i,k,h,1],
                               distance=norm[i,k,h],condition=c[i])
                    if len(items)!=48 or not np.isfinite(norm).all():
                        raise ValueError("Incomplete comparison")
                    raw = results[0.][i][1]
                    row.update(resolution=np.linalg.norm(raw[f,h]-raw[b,h]),
                               box=np.linalg.norm(raw[w,h]-raw[b,h]),
                               median=np.median(norm[:,k]))
                    summary.append(row)
                for i in range(48):
                    for h in range(9):
                        detail.append(dict(beam=beam,halo=family,limit=limit,source=i,offset=h,
                                           core=a[i,f,h,0],shell=a[i,f,h,1],distance=norm[i,f,h],
                                           **{f"r{int(r)}":v for r,v in zip(R,d[i,f,h],strict=True)}))
    write_csv(out/"summary.csv",summary)
    write_csv(out/"fine.csv",detail)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
