"""Joint rotation and third harmonic, with common nuisance parameters for both."""
from pathlib import Path
from functools import partial
from multiprocessing import get_context
import sys
import numpy as np
from ddo133_age import (measure,A,DI,DENSE,RINGS,grid,TASKS,sample,read,write_csv,track,D90,TIMES,KPC)


def score(audit,y,out):
    law=np.array([r["law"] for r in audit])
    age=np.array([r["myr"] for r in audit])
    unit=np.arange(len(y))
    X=np.stack([np.ones(6),np.log(RINGS/132.)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    np.testing.assert_allclose(P@X,0,atol=1e-12)
    rows,stats=[],[]
    for name in ("nfw","dc14","both"):
        qi=unit[law=="qumond"]
        hi=unit[(law!="qumond") if name=="both" else law==name]
        delta=y[qi,None]-y[hi]
        for cut in ("raw","detrend_first","detrend_both"):
            v=delta.copy()
            if cut!="raw":
                v[:,:,0]=delta[:,:,0]@P
            if cut=="detrend_both":
                v[:,:,1]=delta[:,:,1]@P
            real=np.linalg.norm(v[:,:,0].real,axis=-1)
            a,b=np.moveaxis(np.linalg.norm(v,axis=-1),-1,0)
            joint=np.hypot(a,b)
            np.testing.assert_allclose(joint,np.linalg.norm(v,axis=(2,3)),atol=1e-12)
            for key,matrix in (("rotation",real),("first",a),("third",b),("joint",joint)):
                for side,dist,orig,alt in (("Q",matrix,qi,hi),("H",matrix.T,hi,qi)):
                    j=dist.argmin(1)
                    d=dist.min(1)
                    ix=np.arange(len(orig))
                    indices=(ix,j) if side=="Q" else (j,ix)
                    for k,src in enumerate(orig):
                        pair=tuple(i[k] for i in indices)
                        rows.append(dict(family=name,cut=cut,metric=key,side=side,source=src,
                            match=alt[j[k]],distance=d[k],first=a[pair],third=b[pair]))
                    for t in TIMES:
                        select=age[orig]==t
                        k=np.argmin(np.where(select,d,np.inf))
                        pair=tuple(i[k] for i in indices)
                        stats.append(dict(family=name,cut=cut,metric=key,side=side,myr=t,
                            minimum=d[k],median=np.median(d[select]),maximum=d[select].max(),
                            sigma90=d[k]/D90,source=orig[k],match=alt[j[k]],first=a[pair],third=b[pair]))
    write_csv(out/"nearest.csv",rows)
    write_csv(out/"summary.csv",stats)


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
        results=workers.map(partial(track,joint=True),jobs,chunksize=1)
    audit=[dict(index=i,**s) for i,s in enumerate(s for r,v in results for s in r)]
    y=np.vstack([v for r,v in results])

    assert len(audit)==912 and y.shape==(912,2,6)
    prior=base/"ddo133_age_1754249/products"
    ref=read(prior/"audit.csv")
    assert len(ref)==len(audit)
    for old,new in zip(ref,audit,strict=True):
        assert all(old[k]==str(new[k]) for k in ("index","law","ds","dc","myr","width","opened"))
    rings=read(prior/"rings.csv")
    assert len(rings)==5472
    for k,row in enumerate(rings):
        i,r=divmod(k,6)
        assert int(row["index"])==i and float(row["ring"])==RINGS[r]
        assert abs(complex(float(row["real"]),float(row["imag"]))-y[i,1,r])<1e-10
    out.mkdir()
    write_csv(out/"audit.csv",audit)
    write_csv(out/"rings.csv",[dict(index=i,ring=r,first_real=a.real,first_imag=a.imag,third_real=b.real,third_imag=b.imag)
        for i,row in enumerate(y) for r,(a,b) in zip(RINGS,row.T,strict=True)])
    score(audit,y,out)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
