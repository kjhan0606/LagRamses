"""How much projected gas signal remains after a positive halo matches the quadrupole?"""
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np
from ddo133_quadrupole import A,KPC,VIEWS,modes,solve,basis,run,read,write_csv,BEAMS,RINGS


def main(base,out):
    prior=base/"ddo133_shellbeam_1754629/products"
    meta=read(prior/"audit.csv")
    qcurves={}
    with np.load(prior/"centroids.npz") as archive:
        np.testing.assert_array_equal(archive["rings"],RINGS)
        np.testing.assert_array_equal(archive["beams"],BEAMS)
        for i,z in enumerate(archive["coeff"]):
            row=meta[12*i]
            if row["law"]=="q":
                qcurves[int(row["view"]),float(row["width"]),row["exchange"]=="True"]=z
    assert len(qcurves)==36
    density=read(base/"ddo133_finite_halo_1754955/products/density.csv")
    audit=read(base/"ddo133_finite_halo_1754955/products/finite.csv")
    jobs=[]
    r=A*KPC
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"],VIEWS)
        for k,(gp,qp) in enumerate(src["planes"]):
            g,N=modes(gp)
            q,F=modes(qp)
            e,v,den=solve(r,g*r,np.sqrt(q*r),False)
            assert e==0 and den.min()>0
            h=v**2-r*g
            np.testing.assert_allclose(g+h/r,q,atol=1.e-10,rtol=0)
            fit=src["nodes"],src["sigma"][k]
            def rows(table):
                return [a for a in table if int(a["view"])==k and float(a["cap"])==1.]
            cells=rows(density)
            np.testing.assert_allclose([float(a["lo"]) for a in cells],np.r_[0.,r])
            np.testing.assert_allclose([float(a["D"]) for a in cells],np.r_[den,den[-1]])
            c=np.array([complex(float(a["real"]),float(a["imag"])) for a in cells])
            assert max(abs(c))<1
            core=.12*den[0]*r[0]**5*c[0]
            tail=.225*den[-1]*c[-1]
            excess=basis(r,den,len(r)-1)@c[1:-1]
            excess+=np.stack((-3*core/r**4+2*tail*r,2j*(core/r**4+tail*r)))
            gap=F[2]-N[2]
            np.testing.assert_allclose(np.linalg.norm(gap-excess)/np.linalg.norm(gap),
                                       float(rows(audit)[0]["finite_gap"]),atol=1e-12)
            for law,field in (("finite",dict(N)),("exact2",dict(N)),("exact24",dict(N))):
                field[2]=N[2]+excess if law=="finite" else F[2]
                if law=="exact24":
                    field[4]=F[4]
                for w in (11.,16.5):
                    for op in (False,True):
                        jobs.append((k,law,g,field,h,fit,w,op))
            if k==0:
                jobs.append((k,"all",g,F,h,fit,11.,False))
    with get_context("spawn").Pool(4) as pool:
        results=pool.map(run,jobs,chunksize=1)
    curves={key:z for key,z,a in results}
    np.testing.assert_allclose(curves[0,"all",11.,False],qcurves[0,11.,False],atol=1.e-9,rtol=0)
    out.mkdir()
    write_csv(out/"audit.csv",[s for key,z,a in results for s in a])
    np.savez_compressed(out/"centroids.npz",coeff=np.stack([z for key,z,a in results]),rings=RINGS,beams=BEAMS)
    X=np.stack([np.ones(len(RINGS)),np.log(RINGS/132)],axis=1)
    P=np.eye(len(RINGS))-X@np.linalg.pinv(X)
    detail=[]
    for (k,w,op),q in qcurves.items():
        finite,even,twofour=[curves[k,law,w,op] for law in ("finite","exact2","exact24")]
        terms=dict(total=q-finite,quadrupole=even-finite,fourth=twofour-even,odd=q-twofour)
        np.testing.assert_allclose(terms["total"],sum(terms[n] for n in ("quadrupole","fourth","odd")),atol=1.e-13)
        for metric in ("third","local_joint"):
            def rms(z):
                a=z[:,:,1:] if metric=="third" else z@P
                return np.sqrt((abs(a)**2).sum(axis=-2).mean(axis=-1))
            scores={name:rms(z) for name,z in terms.items()}
            for t in range(12):
                for j,beam in enumerate(BEAMS):
                    detail.append(dict(view=k,width=w,exchange=op,myr=10*(t+1),beam=beam,metric=metric,
                                       **{name:v[t,j] for name,v in scores.items()}))
    write_csv(out/"detail.csv",detail)
    summary=[]
    for metric in ("third","local_joint"):
        for beam in BEAMS:
            for age in (0,30,60,90,120):
                group=[s for s in detail if s["metric"]==metric and s["beam"]==beam and (not age or s["myr"]==age)]
                assert len(group)==(36 if age else 432)
                row=dict(metric=metric,beam=beam,myr=age,n=len(group))
                for name in terms:
                    v=[s[name] for s in group]
                    row.update({name+"_median":np.median(v),name+"_max":max(v)})
                row["fourth_gt_odd"]=sum(s["fourth"]>s["odd"] for s in group)
                summary.append(row)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
