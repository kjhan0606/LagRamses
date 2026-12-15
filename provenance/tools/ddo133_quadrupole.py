"""Nonnegative three-dimensional halo quadrupoles for DDO 133 at fixed mean force."""
from pathlib import Path
from multiprocessing import get_context
import sys
import numpy as np
from ddo133_shellbeam import (A,KPC,VIEWS,solve,modes,run,read,write_csv,BEAMS,RINGS)

from rar_quadrupole import CAP, basis, fit


def main(base,out):
    r=A*KPC
    jobs,checks=[],[]
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"],VIEWS)
        for k,(gp,qp) in enumerate(src["planes"]):
            g,N=modes(gp)
            q,F=modes(qp)
            e,v,den=solve(r,g*r,np.sqrt(q*r),False)
            assert e==0 and min(den)>0
            h=v*v-r*g
            np.testing.assert_allclose(g+h/r,q,atol=1.e-10,rtol=0)
            fitdata=src["nodes"],src["sigma"][k]
            target=F[2]-N[2]
            B=basis(r,den,4)
            np.testing.assert_allclose(B.sum(-1),basis(r,den,1)[...,0],atol=1.e-10)
            prev=1.
            for n in (1,4):
                mat=basis(r,den,n)
                coeff=fit(mat,target)
                delta=mat@coeff
                residual=np.linalg.norm(delta-target)/np.linalg.norm(target)
                assert residual<=prev+1.e-10
                prev=residual
                for ix,ids in enumerate(np.array_split(np.arange(1,len(r)),n)):
                    z=coeff[ix]
                    checks.append(dict(view=k,zones=n,inner=A[ids[0]-1],outer=A[ids[-1]],
                        real=z.real,imag=z.imag,contrast=abs(z),axis_deg=-np.angle(z,deg=True)/2,
                        relative_residual=residual,max_force_fraction=max(np.linalg.norm(delta,axis=0)/q)))
                field=N.copy()
                field[2]=N[2]+delta
                for w in (11.,16.5):
                    for op in (False,True):
                        jobs.append((k,n,g,field,h,fitdata,w,op))
            if k==0:
                jobs.append((k,0,g,N,h,fitdata,11.,False))
    prior=base/"ddo133_shellbeam_1754629/products"
    metadata=read(prior/"audit.csv")
    with np.load(prior/"centroids.npz") as data:
        np.testing.assert_array_equal(data["beams"],BEAMS)
        np.testing.assert_array_equal(data["rings"],RINGS)
        old=data["coeff"]
    curves={}
    for i,z in enumerate(old):
        block=metadata[12*i:12*i+12]
        t=block[0]
        assert [int(s["myr"]) for s in block]==list(range(10,121,10))
        curves[int(t["view"]),t["law"],float(t["width"]),t["exchange"]=="True"]=z
    assert len(curves)==108
    with get_context("spawn").Pool(8) as pool:
        result=pool.map(run,jobs,chunksize=1)
    for key,z,audit in result:
        curves[key]=z
    np.testing.assert_allclose(curves[0,0,11.,False],curves[0,"positive",11.,False],atol=1.e-10,rtol=0)
    out.mkdir()
    write_csv(out/"audit.csv",[s for key,z,audit in result for s in audit])
    write_csv(out/"quadrupoles.csv",checks)
    np.savez_compressed(out/"centroids.npz",coeff=np.stack([z for key,z,audit in result]),rings=RINGS,beams=BEAMS)
    score(curves,out)


def score(curves,out):
    X=np.stack([np.ones(6),np.log(RINGS/132)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    rows,summary=[],[]
    for j,beam in enumerate(BEAMS):
        for metric in ("third","joint","local"):
            for t in range(12):
                group=[]
                for (k,law,w,op),z in curves.items():
                    if law!="q":
                        continue
                    row=dict(beam=beam,metric=metric,myr=(t+1)*10,view=k,width=w,exchange=op)
                    for model,name in (("positive","sphere"),(1,"one"),(4,"four")):
                        diff=z[t,j]-curves[k,model,w,op][:,j]
                        if metric=="third":
                            diff=diff[:,1:]
                        if metric=="local":
                            diff=diff@P
                        d=np.linalg.norm(diff,axis=(1,2))
                        row[name]=d.min()
                        row[name+"_age"]=10*(d.argmin()+1)
                        row[name+"_same"]=d[t]
                    group.append(row)
                assert len(group)==36
                rows.extend(group)
                vals={s:np.array([r[s] for r in group]) for s in ("sphere","one","four")}
                summary.append(dict(beam=beam,metric=metric,myr=(t+1)*10,
                    **{s+"_min":min(v) for s,v in vals.items()},**{s+"_max":max(v) for s,v in vals.items()},
                    improved=sum(vals["four"]<vals["sphere"]),
                    median_ratio=np.median(vals["four"]/vals["sphere"])))
    write_csv(out/"matches.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
