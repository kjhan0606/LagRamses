"""Fixed-sky viewing sensitivity on nested nonlinear DDO 133 halo grids."""
from pathlib import Path
import sys
from itertools import product
from multiprocessing import get_context
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist
from ddo133_age import (A,DI,DENSE,RINGS,grid,TASKS,sample,read,write_csv,D90,TIMES,KPC,
                         evolve,smooth,measure)
from ddo133_gradient import axes, INCLINATION_DEG

OFF=list(product((-.15,-.075,0.,.075,.15),(-.11,-.055,0.,.055,.11)))
VIEWS=list(product((0,-2,2),(0,-2,2)))
PHI=np.arange(128)*2*np.pi/128


def geometry():
    ref=axes(INCLINATION_DEG,20.)
    xy=np.stack([np.cos(PHI),np.sin(PHI)])[:,None]*RINGS[:,None]
    sky=np.linalg.solve(ref,xy.reshape(2,-1))
    loc=np.stack([(axes(INCLINATION_DEG+i,20+p)@sky).reshape(xy.shape) for i,p in VIEWS])
    x,y=loc.transpose(1,0,2,3)
    angle=np.arctan2(y,x)
    radius=np.hypot(x,y)
    assert radius.min()>A.min() and radius.max()<A.max()
    coords=np.stack([radius-A[0],angle*128/(2*np.pi)])
    sine=np.sin(np.deg2rad([INCLINATION_DEG+i for i,p in VIEWS]))[:,None,None]
    def project(u,v):
        ur,vt=[map_coordinates(z,coords,order=1,mode="grid-wrap") for z in (u,v)]
        los=sine*(ur*np.sin(angle)+vt*np.cos(angle))
        return np.stack([2*(los*np.exp(-1j*m*PHI)).mean(-1) for m in (1,3)],axis=1)
    # Solid body rotation is linear in sky coordinates for every viewing angle.
    v=np.broadcast_to(A[:,None],(len(A),128))
    test=project(0*v,v)
    np.testing.assert_allclose(test[:,1],0.,atol=.025)
    np.testing.assert_allclose(test[:,0],2*(sine*x*np.exp(-1j*PHI)).mean(-1),atol=.025)
    return project


def run_one(args):
    (law,ds,dc),h,(mono,F),fit,w,op=args
    rows,vec=[],[]
    for v,s in evolve(A,128,mono,F,h,smooth(*fit,w),1.,12,True,min_steps=72,
                      reservoir=op,projector=geometry()):
        assert s["steps"]*10==72*s["myr"] and s["depth"]==0 and np.isfinite(v).all()
        rows.append(dict(law=law,ds=ds,dc=dc,width=w,opened=op,**s))
        vec.append(v)
    return rows,np.stack(vec)


def score(audit,y,out):
    X=np.stack([np.ones(6),np.log(RINGS/132.)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    law=np.array([r["law"] for r in audit])
    coarse=np.array([r["ds"] in (-.15,0.,.15) and r["dc"] in (-.11,0.,.11) for r in audit])
    qi=np.flatnonzero(law=="qumond")
    assert len(qi)==48 and coarse.sum()==912
    rows=[]
    for mode in ("raw","first_flat","both_flat"):
        data=y.copy()
        if mode!="raw":
            data[:,:,0]=y[:,:,0]@P
        if mode=="both_flat":
            data[:,:,1]=y[:,:,1]@P
        def flat(z):
            return np.ascontiguousarray(z).reshape(-1,12).view(float)
        for family in ("nfw","dc14","both"):
            hi=np.flatnonzero((law!="qumond") if family=="both" else law==family)
            dist=cdist(flat(data[qi,0]),flat(data[hi])).reshape(len(qi),len(hi),len(VIEWS))
            prev={}
            for case in ("coarse","dense","inc","pa","free"):
                mask=np.array([case=="free" or (i==0 and p==0) or (case=="inc" and p==0)
                               or (case=="pa" and i==0) for i,p in VIEWS])
                ok=mask[None,:] & (coarse[hi,None] if case=="coarse" else True)
                d=np.where(ok,dist,np.inf).reshape(len(qi),-1)
                best=d.min(1)
                if case!="coarse":
                    assert np.all(best<=prev["coarse" if case=="dense" else "dense"]+1e-10)
                if case=="free":
                    assert np.all(best<=np.minimum(prev["inc"],prev["pa"])+1e-10)
                prev[case]=best
                for k,(j,l) in enumerate(zip(*np.unravel_index(d.argmin(1),dist.shape[1:]))):
                    diff=data[qi[k],0]-data[hi[j],l]
                    assert abs(np.linalg.norm(diff)-best[k])<1.e-10
                    rows.append(dict(mode=mode,family=family,case=case,myr=audit[qi[k]]["myr"],
                        q=qi[k],halo=hi[j],di=VIEWS[l][0],dpa=VIEWS[l][1],distance=best[k],
                        sigma90=best[k]/D90,first=np.linalg.norm(diff[0]),third=np.linalg.norm(diff[1])))
    write_csv(out/"nearest.csv",rows)
    keys=("mode","family","case","myr")
    groups={}
    for r in rows:
        groups.setdefault(tuple(r[k] for k in keys),[]).append(r)
    assert len(groups)==540 and all(len(v)==4 for v in groups.values())
    write_csv(out/"minimum.csv",[min(v,key=lambda r:r["distance"]) for v in groups.values()])

def main(base,images,out):
    fit=measure(images)
    np.testing.assert_array_equal(DENSE[DI],A)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned",offsets=OFF)
        fields={m:sample(data[f"extended_robust_fine_{m}_plane"],A*KPC,32/512) for m in ("q","g")}
    jobs=[(label,h[j,DI],fields["g" if j else "q"],fit,w,b)
          for j,label in enumerate(labels) for w in (11.,16.5) for b in (False,True)]
    assert len(jobs)==204
    geometry()
    with get_context("spawn").Pool(8) as pool:
        results=pool.map(run_one,jobs,chunksize=1)
    audit=[dict(index=i,**s) for i,s in enumerate(s for r,v in results for s in r)]
    y=np.vstack([v for r,v in results])
    assert y.shape==(2448,9,2,6)
    prior=base/"ddo133_pairflow_1754317/products"
    def key(r):
        return tuple(str(r[k]) for k in ("law","ds","dc","width","opened","myr"))
    idx={key(r):i for i,r in enumerate(audit)}
    assert len(idx)==2448
    old=[idx[key(r)] for r in read(prior/"audit.csv")]
    ref=read(prior/"rings.csv")
    assert len(old)==912 and len(ref)==5472
    for k,row in enumerate(ref):
        i,r=divmod(k,6)
        assert int(row["index"])==i and float(row["ring"])==RINGS[r]
        target=[complex(float(row[m+"_real"]),float(row[m+"_imag"])) for m in ("first","third")]
        np.testing.assert_allclose(y[old[i],0,:,r],target,atol=1.e-10,rtol=0)
    out.mkdir()
    write_csv(out/"audit.csv",audit)
    np.savez_compressed(out/"projected.npz",angles=VIEWS,ring=RINGS,harmonics=y)
    score(audit,y,out)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
