"""Refit and transfer the same halo multipoles across three gravity grids."""
from pathlib import Path
import sys
import numpy as np
from ddo133_map_contrast import measure,sample,R,basis,solve,read,write_csv


def main(base,out):
    ref=base/"ddo133_map_contrast_1755337/products"
    old=read(ref/"bounds.csv")
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as src:
        grids={n:{m+"_plane":src[f"extended_robust_{label}_{m}_plane"] for m in "gq"}
               for n,label in ((256,"base"),(512,"fine"))}
    with np.load(base/"ddo133_gravity_refine_1754134/products/planes.npz") as src:
        grids[1024]={m+"_plane":src[m] for m in "gq"}
    models={}
    fits={}
    rows=[]
    for n,planes in grids.items():
        dx=32/n
        (g,N),(q,F)=[sample(planes[m+"_plane"],R,dx) for m in "gq"]
        e,v,den=solve(R,g*R,np.sqrt(q*R),False)
        assert e==0 and den.min()>0
        core=.12*den[0]*R[0]**5*np.r_[-3/R**4,2j/R**4]
        tail=.225*den[-1]*np.r_[2*R,2j*R]
        H=np.column_stack((core,basis(R,den,146).reshape(294,146),tail))
        b=(F[2]-N[2]).ravel()
        models[n]=b,H,g,q
        for tol in (.1,.05,.01):
            result,w=measure(planes,"",dx,tol)
            assert result["status"]=="fit"
            c=np.r_[w[-2],w[294:-2],w[-1]]
            assert max(abs(c))<1
            fits[n,tol]=c
            np.testing.assert_allclose(np.linalg.norm(b-H@c)/np.linalg.norm(b),result["gap"],atol=1e-12)
            if tol==.1 and n<1024:
                label="base" if n==256 else "fine"
                check,=[z for z in old if (z["task"],z["light"],z["gas"],z["mesh"])==("5","extended","robust",label)]
                for key in ("lower","upper"):
                    np.testing.assert_allclose(result[key],float(check[key]),atol=1e-10,rtol=0)
            rows.append(dict(n=n,tol=tol,**result))
    transfer=[]
    for (n,t),c in fits.items():
        b,H,g,q=models[n]
        for k,(d,J,x,y) in models.items():
            if n==k:
                continue
            norm=np.linalg.norm(d)
            assert min(x+q-g)>0
            transfer.append(dict(source=n,destination=k,tol=t,target_change=np.linalg.norm(d-b)/norm,
                frozen_gap=np.linalg.norm(d-H@c)/norm,updated_mean_gap=np.linalg.norm(d-J@c)/norm,
                frozen_mean_max_kms=max(abs(np.sqrt(R*(x+q-g))-np.sqrt(R*y)))))
    out.mkdir()
    write_csv(out/"fits.csv",rows)
    write_csv(out/"transfer.csv",transfer)
    np.savez_compressed(out/"coeff.npz",**{f"n{n}_t{round(t*100)}":c for (n,t),c in fits.items()})


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
