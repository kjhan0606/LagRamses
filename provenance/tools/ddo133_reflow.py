"""Matched source deprojection and velocity projection for DDO 133."""
from pathlib import Path
import sys
from multiprocessing import get_context
import numpy as np
from scipy.spatial.distance import cdist
from ddo133_viewgrid import (grid,TASKS,OFF,VIEWS,read,write_csv,run_one,A,KPC,DI,sample,score,RINGS,D90)


def one_view(job):
    k,args=job
    audit,y=run_one(args)
    return audit,y[:,k]


def joint(y,audit,out):
    # Primary comparison uses an identical viewing geometry for both laws.
    # Also allow independent views as a nuisance-parameter stress test.
    X=np.stack((np.ones(6),np.log(RINGS/132.)),axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    q=np.array([j for j,s in enumerate(audit) if s["law"]=="qumond"])
    assert len(q)==48 and y.shape==(2448,9,2,6)
    result=[]
    def vec(x):
        return np.ascontiguousarray(x).reshape(-1,12).view(float)
    for mode in ("raw","first_flat","both_flat"):
        z=y.copy()
        if mode!="raw":
            z[:,:,0]=y[:,:,0]@P
        if mode=="both_flat":
            z[:,:,1]=y[:,:,1]@P
        for family in ("nfw","dc14"):
            h=np.array([j for j,s in enumerate(audit) if s["law"]==family])
            assert len(h)==1200
            for k,(di,dp) in enumerate(VIEWS):
                distance=cdist(vec(z[q,k]),vec(z[h])).reshape(len(q),len(h),9)
                for tag,d in (("common",distance[:,:,k:k+1]),("independent",distance)):
                    ix=d.reshape(len(q),-1).argmin(1)
                    a,b=np.unravel_index(ix,d.shape[1:])
                    for src,j,l in zip(q,a,b,strict=True):
                        view=k if tag=="common" else l
                        delta=z[src,k]-z[h[j],view]
                        norm=np.linalg.norm(delta)
                        result.append(dict(mode=mode,family=family,trial=tag,myr=audit[src]["myr"],
                            q=src,qview=k,halo=h[j],hview=view,gap=norm,sigma90=norm/D90,
                            first=np.linalg.norm(delta[0]),third=np.linalg.norm(delta[1])))
    assert len(result)==5184
    write_csv(out/"choices.csv",result)
    groups={}
    for r in result:
        key=r["mode"],r["trial"],r["myr"]
        groups.setdefault(key,[]).append(r)
    assert len(groups)==72 and all(len(g)==72 for g in groups.values())
    write_csv(out/"joint.csv",[min(g,key=lambda r:r["gap"]) for g in groups.values()])


def main(base,out,ncpu):
    ref=base/"ddo133_viewscore_1754439/products"
    old=read(ref/"audit.csv")
    with np.load(ref/"projected.npz") as prev:
        y=prev["harmonics"].copy()
        np.testing.assert_array_equal(prev["angles"],VIEWS)
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as fields:
        np.testing.assert_array_equal(fields["angles"],VIEWS)
        labels,h=grid(float(fields["stellar"]),TASKS[5][0],"assigned",offsets=OFF)
        planes=fields["planes"]
        nodes=fields["nodes"]
        sigma=fields["sigma"]
    def ident(r):
        return tuple(str(r[key]) for key in ("law","ds","dc","width","opened","myr"))
    # Index zero is the checked original orientation. Never reuse a projected
    # alternative as an evolved state for a changed baryonic map.
    audits=[dict(view=0,**r) for r in old]
    for r in old:
        r["myr"]=int(float(r["myr"]))
        r["ds"]=float(r["ds"])
        r["dc"]=float(r["dc"])
    y[:,1:]=np.nan
    out.mkdir()
    with get_context("spawn").Pool(ncpu) as pool:
        for k in range(1,len(VIEWS)):
            pair=[sample(p,A*KPC,32/512) for p in planes[k]]
            jobs=[(k,(label,h[j,DI],pair[int(j==0)],(nodes,sigma[k]),w,b))
                  for j,label in enumerate(labels) for w in (11.,16.5) for b in (False,True)]
            results=pool.map(one_view,jobs,chunksize=1)
            rows=[dict(view=k,index=i,**r) for i,r in enumerate(s for a,v in results for s in a)]
            assert all(ident(t)==ident(r) for t,r in zip(old,rows,strict=True))
            y[:,k]=np.vstack([v for a,v in results])
            audits.extend(rows)
            np.savez_compressed(out/f"view{k}.npz",harmonics=y[:,k])
            print("completed view",k,flush=True)
    assert len(audits)==22032 and np.isfinite(y).all()
    write_csv(out/"audit.csv",audits)
    score(old,y,out)
    joint(y,old,out)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
