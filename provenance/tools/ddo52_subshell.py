"""Hold measured radii fixed while resolving the unknown halo between them."""
from pathlib import Path
import sys
import numpy as np
from ddo52_force_resolution import source_inputs
from ddo133_map_contrast import sample,read,write_csv,basis,solve,bracket,support


def main(base,out):
    parent=base/"ddo52_contrast_bound_1755402/products"
    old=read(parent/"bounds.csv")
    _,_,light,_,_,_=source_inputs()
    a=np.arange(36.,109.)
    r=a*light["kpc_per_arcsec"]
    take=np.arange(0,len(a),9)
    idx=np.r_[take,take+len(a)]
    rows=[]
    archive={}
    for gas in ("natural","robust"):
        for n in (256,512):
            with np.load(parent/f"{gas}_{n}.npz") as p:
                (g,N),(q,F)=[sample(p[m+"_plane"],r,64/n) for m in "gq"]
            b=(F[2]-N[2]).ravel()
            scale=np.linalg.norm(b[idx])
            b/=scale
            for step in (9,1):
                x=r[::step]
                e,_,D=solve(x,g[::step]*x,np.sqrt(q[::step]*x),False)
                assert e==0 and min(D)>0
                den=np.r_[D[0],np.repeat(D[1:],step)]
                M=basis(r,den,72).reshape(len(b),72)/scale
                if step==9:
                    merged=M[idx].reshape(len(idx),8,9).sum(-1)
                    np.testing.assert_allclose(merged,basis(x,D,8).reshape(len(idx),8)/scale,atol=1e-11)
                core=.12*den[0]*r[0]**5*np.r_[-3/r**4,2j/r**4]
                tail=.225*den[-1]*np.r_[2*r,2j*r]
                T=np.column_stack((core,tail))/scale
                Q,_=np.linalg.qr(T[idx])
                P=lambda v:v-Q@(Q.conj().T@v)
                for t in (.1,.05,.01):
                    result,floor,w=bracket(P(M[idx]),P(b[idx]),t)
                    assert result is not None
                    low,hi,c=result
                    tide=np.linalg.lstsq(T[idx],b[idx]-M[idx]@c,rcond=None)[0]
                    resid=b-M@c-T@tide
                    err=np.linalg.norm(resid[idx])
                    assert err<=t+1e-12
                    lifted=np.zeros_like(b)
                    lifted[idx]=P(w)/np.linalg.norm(P(w))
                    np.testing.assert_allclose(T.conj().T@lifted,0,atol=1e-12)
                    lower=(np.vdot(lifted,b).real-t)/support(M,lifted,64,a)
                    assert lower<=low+1e-10
                    prev,=[s for s in old if s["gas"]==gas and int(s["n"])==n and int(s["step"])==9 and float(s["tol"])==t]
                    if step==9 and prev["status"]=="fit":
                        assert lower<=float(prev["upper"]) and hi>=float(prev["lower"])
                    between=np.setdiff1d(np.arange(len(b)),idx)
                    heldout=np.linalg.norm(resid[between])/np.linalg.norm(b[between])
                    rows.append(dict(gas=gas,n=n,mean_step=step,tol=t,lower=lower,upper=hi,
                                     core=abs(tide[0]),tail=abs(tide[1]),sampled=err,interior=heldout))
                    archive[f"{gas}_{n}_{step}_{round(t*100)}"]=np.r_[lifted,c,tide]
    assert len(rows)==24
    out.mkdir()
    write_csv(out/"profiles.csv",rows)
    np.savez_compressed(out/"witness.npz",**archive)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
