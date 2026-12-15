"""Certified peak halo contrasts at specified relative force tolerances."""
import sys
from pathlib import Path
import numpy as np
from ddo133_quadrupole import A,KPC,VIEWS,modes,basis,solve,read,write_csv


def bracket(M,b,tol):
    # Each unit w gives a necessary cap via the support function of complex discs.
    u=np.linalg.lstsq(M,b,rcond=None)[0]
    d=b-M@u
    floor=np.linalg.norm(d)
    if floor>tol:
        w=d/floor
        assert (np.vdot(w,b).real-abs(M.conj().T@w).sum())>tol
        return None,floor,w
    high=max(abs(u))
    best=u
    low=0.
    witness=None
    weights=np.linalg.norm(M,axis=0)
    B=M/weights
    H=B.conj().T@B
    h=B.conj().T@b
    L=np.linalg.eigvalsh(H)[-1]
    x=u*weights
    for _ in range(24):
        if high-low<0.0005 or low>1:
            break
        cap=(low+high)/2
        radii=weights*cap
        z=x
        for i in range(50000):
            y=z-(H@z-h)/L
            new=y/np.maximum(1,abs(y)/radii)
            z,x=new+i/(i+3)*(new-x),new
            if i%25:
                continue
            d=b-B@x
            err=np.linalg.norm(d)
            if err<=tol:
                high,best=cap,x/weights
                break
            w=d/err
            lower=(np.vdot(w,b).real-tol)/abs(M.conj().T@w).sum()
            if lower>low:
                low,witness=lower,w
            if lower>=cap or high-low<0.0005:
                break
        else:
            raise RuntimeError((tol,cap,low,high,err))
    assert witness is not None and low<=high+1e-10
    if low>1:
        return None,floor,witness
    assert high-low<0.0005 and high<=1 and max(abs(best))<=high+1e-12
    assert np.linalg.norm(b-M@best)<=tol+1e-12
    return (low,high,best),floor,witness


def main(base,out):
    old=read(base/"ddo133_finite_halo_1754955/products/finite.csv")
    r=A*KPC
    rows=[]
    archive={}
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"],VIEWS)
        for k,(gp,qp) in enumerate(src["planes"]):
            g,N=modes(gp)
            q,F=modes(qp)
            e,v,den=solve(r,g*r,np.sqrt(q*r),False)
            assert e==0 and den.min()>0
            target=(F[2]-N[2]).ravel()
            norm=np.linalg.norm(target)
            b=target/norm
            core=.12*den[0]*r[0]**5*np.r_[-3/r**4,2j/r**4]
            tail=.225*den[-1]*np.r_[2*r,2j*r]
            shell=basis(r,den,146).reshape(len(b),146)
            full=np.column_stack((core,shell,tail))/norm
            archive[f"M{k}"]=full
            archive[f"b{k}"]=b
            for n in (1,4,8,16,32,64,146):
                groups=np.array_split(np.arange(146),n)
                M=np.column_stack([core]+[shell[:,ids].sum(1) for ids in groups]+[tail])/norm
                for tol in (.10,.05,.01):
                    fit,floor,w=bracket(M,b,tol)
                    if n==146:
                        ref,=[a for a in old if int(a["view"])==k and float(a["cap"])==1]
                        assert floor<=float(ref["finite_gap"])+1e-9
                    key=f"v{k}_n{n}_t{round(100*tol)}"
                    archive[key+"_w"]=w
                    row=dict(view=k,zones=n,tolerance=tol,unconstrained_gap=floor,
                             min_width_kpc=min(map(len,groups))*KPC,max_width_kpc=max(map(len,groups))*KPC,
                             feasible=int(fit is not None),lower="",upper="",gap="",core="",tail="")
                    if fit is not None:
                        lo,hi,c=fit
                        lifted=np.r_[c[0],np.repeat(c[1:-1],list(map(len,groups))),c[-1]]
                        archive[key+"_c"]=lifted
                        gap=np.linalg.norm(b-full@lifted)
                        assert gap<=tol+1e-12
                        row.update(lower=lo,upper=hi,gap=gap,core=abs(c[0]),tail=abs(c[-1]))
                    else:
                        assert np.vdot(w,b).real-abs(M.conj().T@w).sum()>tol
                    rows.append(row)
                print(k,n,floor,flush=True)
    assert len(rows)==189
    out.mkdir()
    write_csv(out/"bounds.csv",rows)
    np.savez_compressed(out/"certificates.npz",**archive)
    summary=[]
    for n in (1,4,8,16,32,64,146):
        for t in (.10,.05,.01):
            block=[s for s in rows if s["zones"]==n and s["tolerance"]==t]
            ok=[s for s in block if s["feasible"]]
            summary.append(dict(zones=n,tol=t,feasible=len(ok),floor_min=min(s["unconstrained_gap"] for s in block),
                                floor_max=max(s["unconstrained_gap"] for s in block),
                                cap_min=min((s["lower"] for s in ok),default=""),
                                cap_max=max((s["upper"] for s in ok),default="")))
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
