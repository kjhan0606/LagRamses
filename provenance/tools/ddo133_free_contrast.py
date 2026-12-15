"""Annular bounds allowing arbitrary inner and outer quadrupole moments."""
from pathlib import Path
import sys
import numpy as np
from ddo133_contrast_bound import bracket,A,read,write_csv


def support(M,w,n,A=A):
    # In log source radius u, the response within a constant-density shell
    # is alpha + beta exp(5u). Integrate the secant upper bound on its modulus.
    lo,hi=A[:-1].astype(float),A[1:].astype(float)
    z=(w.conj()[:,None]*M).reshape(2,len(A),-1).sum(axis=0)
    inside=np.arange(len(A))[:,None]<=np.arange(len(lo))[None,:]
    a=(z*inside).sum(axis=0)/np.log(hi/lo)
    b=(z*~inside).sum(axis=0)*5/(hi**5-lo**5)
    u=np.linspace(np.log(lo),np.log(hi),n+1)
    du=np.diff(u,axis=0)
    f=abs(a+b*np.exp(5*u))
    right=1/(5*du)-1/np.expm1(5*du)
    assert np.all((right>0)&(right<1))
    bound=(du*((1-right)*f[:-1]+right*f[1:])).sum()
    assert bound+1e-12>=abs(M.conj().T@w).sum()
    return bound


def main(base,out):
    parent=base/"ddo133_contrast_bound_1755289/products"
    fixed=read(parent/"bounds.csv")
    rows=[]
    cert={}
    with np.load(parent/"certificates.npz") as data:
        for k in range(9):
            full,b=data[f"M{k}"],data[f"b{k}"]
            M,T=full[:,1:-1],full[:,[0,-1]]
            Q,_=np.linalg.qr(T)
            P=lambda v:v-Q@(Q.conj().T@v)
            for t in (.10,.05,.01):
                result,floor,w=bracket(P(M),P(b),t)
                low,hi,c=result
                w=P(w)
                w/=np.linalg.norm(w)
                np.testing.assert_allclose(T.conj().T@w,0,atol=1e-12)
                tide=np.linalg.lstsq(T,b-M@c,rcond=None)[0]
                residual=np.linalg.norm(b-M@c-T@tide)
                assert residual<=t+1e-10
                num=np.vdot(w,b).real-t
                discrete=num/abs(M.conj().T@w).sum()
                np.testing.assert_allclose(discrete,low,atol=1e-10)
                s1,s8,s64=[support(M,w,n) for n in (1,8,64)]
                assert s64<=s8+1e-12 and s8<=s1+1e-12
                continuous=num/s64
                row,=[r for r in fixed if int(r["view"])==k and int(r["zones"])==146 and float(r["tolerance"])==t]
                assert continuous<=low+1e-10 and low<=float(row["upper"])+1e-10
                rows.append(dict(view=k,tol=t,continuous_lower=continuous,discrete_lower=low,upper=hi,
                                 fixed_upper=row["upper"],residual=residual,core=abs(tide[0]),tail=abs(tide[1]),
                                 lower_one=num/s1,lower_eight=num/s8))
                cert[f"v{k}_t{round(100*t)}"]=np.r_[w,c,tide]
    out.mkdir()
    write_csv(out/"contrast.csv",rows)
    np.savez_compressed(out/"witness.npz",**cert)
    for t in (.10,.05,.01):
        block=[s for s in rows if s["tol"]==t]
        print(t,min(s["continuous_lower"] for s in block),max(s["upper"] for s in block),
              max(s["upper"]-s["continuous_lower"] for s in block),
              max(s["core"] for s in block),max(s["tail"] for s in block))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
