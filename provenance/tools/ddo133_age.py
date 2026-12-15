"""Finite-family separation of DDO 133 third harmonics under uncertain forcing age."""
from pathlib import Path
import sys
import numpy as np
from multiprocessing import get_context
from scipy.special import ndtri
from ddo133_hiwalls import smooth,measure
from ddo133_tracer import (read,RINGS,grid,TASKS,evolve,KPC,DENSE,sample,write_csv)

D90=2*ndtri(.90)
A=np.arange(64.,211.)
DI=np.searchsorted(DENSE,A)
TIMES=range(10,121,10)


def track(args,*,joint=False):
    label,h,forces,fitdata,width,op=args
    law,ds,dc=label
    slope=smooth(*fitdata,width)
    mono,F=forces
    audit=[]
    path=[]
    for v,s in evolve(A,128,mono,F,h,slope,1.,12,True,min_steps=72,reservoir=op,joint=joint):
        assert s["steps"]*10==72*s["myr"] and s["depth"]==0 and np.isfinite(v).all()
        audit.append(dict(law=law,ds=ds,dc=dc,width=width,opened=op,**s))
        path.append(v)
    return audit,np.stack(path)


def score(audit,y,out):
    # Rows correspond to individual model histories at ten-Myr intervals.
    X=np.stack([np.ones(6),np.log(RINGS/132.)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    np.testing.assert_allclose(P@X,0,atol=1.e-13)
    np.testing.assert_allclose(P@P,P,atol=1.e-13)
    law=np.array([s["law"] for s in audit])
    age=np.array([s["myr"] for s in audit])
    width=np.array([s["width"] for s in audit])
    op=np.array([s["opened"] for s in audit])
    unit=np.arange(len(y))
    rows,summary=[],[]
    for shape,field in (("all",y),("detrended",y@P)):
        for name in ("dc14","nfw","both"):
            qi=unit[law=="qumond"]
            hi=unit[(law!="qumond") if name=="both" else law==name]
            gap=np.linalg.norm(field[qi,None]-field[hi],axis=2)
            same_w=width[qi,None]==width[hi]
            same_b=op[qi,None]==op[hi]
            same_t=age[qi,None]==age[hi]
            for tag,mask in (("matched",same_w&same_b&same_t),("age_free",same_b&same_w),
                             ("all_free",np.ones_like(gap,dtype=bool))):
                d=np.where(mask,gap,np.inf)
                for side,matrix,x,z in (("Q",d,qi,hi),("H",d.T,hi,qi)):
                    j=matrix.argmin(1)
                    dist=matrix.min(1)
                    assert np.isfinite(dist).all()
                    for origin,match,value in zip(x,z[j],dist,strict=True):
                        rows.append(dict(shape=shape,family=name,choice=tag,side=side,
                            source=origin,nearest=match,gap=value,sigma90=value/D90))
                    for t in TIMES:
                        keep=age[x]==t
                        g=dist[keep]
                        k=np.argmin(np.where(keep,dist,np.inf))
                        summary.append(dict(shape=shape,family=name,choice=tag,side=side,myr=t,
                            count=len(g),minimum=g.min(),median=np.median(g),maximum=g.max(),
                            sigma90_min=g.min()/D90,source=x[k],nearest=z[j[k]]))
    write_csv(out/"nearest.csv",rows)
    write_csv(out/"summary.csv",summary)


def main(base,images,out):
    fitdata=measure(images)
    np.testing.assert_array_equal(DENSE[DI],A)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        fields={k:sample(data[f"extended_robust_fine_{k}_plane"],A*KPC,32/512) for k in ("q","g")}
    jobs=[(label,h[j,DI],fields["g" if j else "q"],fitdata,w,b)
          for j,label in enumerate(labels) for w in (11.,16.5) for b in (False,True)]
    assert len(jobs)==76
    with get_context("spawn").Pool(4) as workers:
        results=workers.map(track,jobs,chunksize=1)
    audit=[dict(index=i,**s) for i,s in enumerate(s for r,v in results for s in r)]
    y=np.vstack([v for r,v in results])
    assert len(audit)==912 and y.shape==(912,6)
    old=read(base/"ddo133_reservoir_1754222/products/rings.csv")
    check=[]
    for i,s in enumerate(audit[:48]):
        ref=[r for r in old if int(r["pad"])==24 and float(r["width"])==s["width"] and int(r["myr"])==s["myr"]]
        np.testing.assert_array_equal([float(r["ring"]) for r in ref],RINGS)
        label="open" if s["opened"] else "closed"
        last=np.array([complex(float(r[label+"_real"]),float(r[label+"_imag"])) for r in ref])
        j=i+48*labels.index(("dc14",-.15,-.11))
        diff=np.linalg.norm(y[i]-y[j]-last)
        check.append(dict(index=i,step_change=diff))
    out.mkdir()
    write_csv(out/"audit.csv",audit)
    write_csv(out/"steps.csv",check)
    write_csv(out/"rings.csv",[dict(index=i,ring=r,real=v.real,imag=v.imag)
        for i,row in enumerate(y) for r,v in zip(RINGS,row,strict=True)])
    score(audit,y,out)
    print("Max step change",max(r["step_change"] for r in check))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
