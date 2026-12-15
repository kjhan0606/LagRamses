"""Out-of-library finite halos, with the earlier thresholds and templates frozen."""
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
from ddo133_quadnoise import A,KPC,solve,basis,prepare,folder,inject,read,write_csv,AGES

NAMES=("q","sphere","cap30","cap100")


def generate(base):
    jobs,_=prepare(base,folder)
    q,d=[row for row in jobs if row[0]==0][:2]
    assert q[4][0]=="qumond" and d[4][0]=="nfw"
    mono,F=q[-1]
    g,N=d[-1]
    r=A*KPC
    e,v,den=solve(r,g*r,np.sqrt(mono*r),False)
    assert e==0 and min(den)>0
    h=v*v-g*r
    fields=[(mono,F,h*0),(g,N,h)]
    src=base/"ddo133_finite_halo_1754955/products"
    for cap in (.3,1.):
        def select(name):
            return [a for a in read(src/name) if int(a["view"])==0 and float(a["cap"])==cap]
        cells=select("density.csv")
        np.testing.assert_allclose([float(a["lo"]) for a in cells],np.r_[0.,r])
        np.testing.assert_allclose([float(a["D"]) for a in cells],np.r_[den,den[-1]])
        c=np.array([complex(float(a["real"]),float(a["imag"])) for a in cells])
        assert max(abs(c))<=cap+1e-12
        core=.12*den[0]*r[0]**5*c[0]
        tail=.225*den[-1]*c[-1]
        delta=basis(r,den,len(r)-1)@c[1:-1]
        delta+=np.stack((-3*core/r**4+2*tail*r,2j*(core/r**4+tail*r)))
        gap=F[2]-N[2]
        row,=select("finite.csv")
        np.testing.assert_allclose(np.linalg.norm(gap-delta)/np.linalg.norm(gap),
                                   float(row["finite_gap"]),atol=1e-12,rtol=0)
        field=N.copy()
        field[2]=N[2]+delta
        fields.append((g,field,h))
    return inject(0,q,base,fields,NAMES)


def main(base,out):
    saved=generate(base)
    prior=base/"ddo133_quadscore_1754708/products"
    limits=read(prior/"limits.csv")
    previous=read(prior/"scores.csv")
    X=np.column_stack((np.ones(6),np.log(np.arange(110,166,11)/132)))
    rows=[]
    with np.load(base/"ddo133_quadnoise_1754679/products/mock.npz") as data:
        assert list(data["names"])==["q","sphere","one","four"]
        np.testing.assert_array_equal(data["ages"],AGES)
        for tag in ("NA","R"):
            for suffix in ("ref","trials"):
                key=f"{tag}_0_{suffix}"
                np.testing.assert_allclose(saved[key][:2],data[key][:2],rtol=0,atol=1e-8)
            ref=np.stack([data[f"{tag}_{k}_ref"] for k in (0,9)])
            test=saved[f"{tag}_0_trials"]
            for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
                templates=(P@ref[...,3:5]).reshape(-1,12)
                trials=(P@test[...,3:5]).reshape(-1,12)
                d=cdist(trials,templates).reshape(4,3,144,2,4,12).min(axis=(3,5))
                assert np.isfinite(d).all()
                for lib,n in (("sphere",2),("expanded",4)):
                    dist=np.stack((d[...,0],d[...,1:n].min(axis=-1)),axis=-1)
                    ok=np.zeros_like(dist,dtype=bool)
                    for z in limits:
                        if (z["tag"],z["metric"],z["library"])!=(tag,metric,lib):
                            continue
                        f,s=int(z["fold"]),int(z["side"])
                        sl=slice(36*f,36*f+36)
                        ok[:,:,sl,s]=dist[:,:,sl,s]<=float(z["radius"])
                    for i,name in enumerate(NAMES):
                        for j,age in enumerate(AGES):
                            a,b=ok[i,j].T
                            masks=(a&~b,b&~a,a&b,~a&~b)
                            counts=dict(zip(("q_only","halo_only","both","neither"),map(np.count_nonzero,masks)))
                            assert sum(counts.values())==144
                            if i<2:
                                old,=[z for z in previous if (z["tag"],z["metric"],z["library"],z["centre"],z["source"],int(z["age"]))==(tag,metric,lib,"p3",name,age)]
                                for key,m in zip(("correct","wrong","both","neither"),(i,1-i,2,3)):
                                    assert int(old[key])==np.count_nonzero(masks[m])
                            rows.append(dict(tag=tag,metric=metric,library=lib,source=name,age=age,**counts))
    assert len(rows)==96
    out.mkdir()
    write_csv(out/"counts.csv",rows)
    np.savez_compressed(out/"mock.npz",ages=AGES,names=NAMES,**saved)


if __name__=="__main__":
    main(*map(Path,sys.argv[2:]))
