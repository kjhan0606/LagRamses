"""One rotating potential per DDO 133 configuration across all 18 tests."""
from pathlib import Path
import csv
import sys
import json
import numpy as np
from scipy.optimize import minimize,nnls
from astropy.coordinates import SkyCoord
from ddo133_support import (R,D90,RESULTS,OUTER,NATIVE,forces,solve,operators,grid,TASKS,
                           MESHES,radio,LIGHT,write_csv,PRESSURE,response)


def minimax(signals,caps):
    # Each squared norm is x'Gx + 2g'x + h. The first block is bounded by t.
    n=len(signals)
    def blocks(items):
        a,b=map(np.stack,zip(*items))
        return (a.transpose(0,2,1)@a,np.einsum("ijk,ij->ik",a,b),np.sum(b*b,axis=1))
    G,g,h=[np.concatenate((u,v)) for u,v in zip(blocks(signals),blocks(caps))]
    obj=np.r_[np.ones(n),np.zeros(len(caps))]
    def slack(z):
        x=z[:4]
        return 1-obj+obj*z[4]-(G@x+2*g)@x-h
    def jac(z):
        return np.column_stack((-2*(G@z[:4]+g),obj))
    fit=minimize(lambda z:z[-1],np.r_[np.zeros(4),h[:n].max()],jac=lambda z:np.eye(5)[4],
                 method="SLSQP",constraints=dict(type="ineq",fun=slack,jac=jac),
                 options=dict(maxiter=500,ftol=1.e-12))
    z=fit.x
    x=z[:4]
    active=slack(z)<1.e-6
    lam=np.zeros(len(h))
    lam[active]=nnls(jac(z)[active].T,np.eye(5)[4])[0]
    lam/=lam[:n].sum()
    Q=np.einsum("i,ijk->jk",lam,G)
    v=lam@g
    lower=lam@(h-1+obj)-v@np.linalg.solve(Q,v)
    if min(slack(z)[n:])<0:
        l,r=0.,1.
        for _ in range(55):
            mid=(l+r)/2
            if min(slack(mid*z)[n:])>=0:
                l=mid
            else:
                r=mid
        x=x*l
    vals=(G@x+2*g)@x+h
    upper=max(vals[:n])
    assert max(vals[n:])<=1+1.e-9 and -1.e-8<=upper-lower<1.e-5,(fit.message,upper,lower)
    return 100*x,np.sqrt(max(lower,0)),np.sqrt(upper)


def real(z):
    return np.concatenate((z.real,z.imag),axis=1)


def run(base,images,out):
    parent=RESULTS/"ddo133_support_1754018/products"
    with (parent/"selected.csv").open() as f:
        chosen=list(csv.DictReader(f))
    with (parent/"fits.csv").open() as f:
        ref={(int(r["index"]),r["mesh"],r["beam"],float(r["support"])):r for r in csv.DictReader(f)}
    assert len(chosen)==54 and len(ref)==972
    sky,f,_,_=radio(images,"robust")
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    ops=list(operators(sky[f>0],f[f>0],p3,1))
    rows=[]
    for t in chosen:
        index=int(t["index"])
        task=int(t["task"])
        ml,i=TASKS[task]
        assert i==1
        light,gas=t["light"],t["gas"]
        signals,caps,checks=[],[],[]
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as z:
            labels,h=grid(float(z[light+"_mass"]),ml,"assigned")
            j=labels.index((t["halo"],float(t["ds"]),float(t["dc"])))
            for mesh,(box,n) in MESHES.items():
                key=f"{light}_{gas}_{mesh}_"
                (q,Q),(b,B)=[forces(z[key+m+"_plane"],box/n,z[key+m+"_mean"][1]) for m in ("q","g")]
                for support in PRESSURE:
                    v=np.sqrt(b*R+h[j,NATIVE[OUTER]]-support)
                    y,_,okq=response(np.sqrt(q*R-support),Q)
                    x,e4,okh=response(v,B)
                    assert okq and okh
                    F=np.zeros((6,2,5),complex)
                    F[:,:,0]=B[2].T
                    for m,(k,c) in enumerate(((0,1),(0,1j),(2,1),(2,1j)),1):
                        F[:,:,m]=100*(R/R[-1])[:,None]**k/R[:,None]*np.array([-k,-2j])*c
                    omg=v/R
                    freq=.5*omg+2j*(omg-10)
                    M=np.stack([np.stack([freq,-2*omg],-1),
                                np.stack([np.gradient(v,R,edge_order=2)+omg,freq],-1)],-2)
                    vel=real(np.linalg.solve(M,F))/((.2-e4)*v)[:,None,None]
                    force=real(F[:,:,1:])*(R/(.1*v**2))[:,None,None]
                    caps.extend(zip(vel[:,:,1:],vel[:,:,0]))
                    caps.extend(zip(force,np.zeros((6,4))))
                    design=np.stack([solve(v,2,*F[:,:,k].T,10.,.5)[1] for k in range(1,5)],axis=1)
                    for beam,_,_,op in ops:
                        tag=(index,mesh,beam,support)
                        d=op@(y-x)/D90
                        assert abs(np.linalg.norm(d)-float(ref[tag]["spherical"]))<1.e-9
                        signals.append((op@design/D90,-d))
                        checks.append((tag,op,v,y,B))
        coeff,lo,hi=minimax(signals,caps)
        c0,c2=complex(*coeff[:2]),complex(*coeff[2:])
        fr=-2*c2*R/R[-1]**2
        ft=-2j*(c0+c2*(R/R[-1])**2)/R
        replay=[]
        for tag,op,v,y,B in checks:
            pert={2:B[2]+np.stack((fr,ft)),4:B[4]}
            x,e4,_=response(v,pert)
            e2=solve(v,2,*pert[2],10.,.5)[2]
            ratio=np.linalg.norm(op@(y-x))/D90
            peak=max(np.hypot(abs(fr),abs(ft))*R/v**2)
            assert peak<=.1+1.e-9 and max(e2+e4)<=.2+1.e-9 and ratio>=float(ref[tag]["lower"])-1.e-8
            replay.append((ratio,peak,max(e2+e4)))
        dist,strength,amp=np.max(replay,axis=0)
        assert abs(dist-hi)<1.e-9 and hi<=max(np.linalg.norm(b) for _,b in signals)+1.e-9
        rows.append(dict(index=index,halo=t["halo"],lower=lo,upper=hi,peak_force=strength,peak_amp=amp,
                         a=coeff[0],b=coeff[1],c=coeff[2],d=coeff[3]))
    out.mkdir()
    write_csv(out/"common.csv",rows)
    stats=[]
    for halo in ("nfw","dc14"):
        s=[r for r in rows if r["halo"]==halo]
        stats.append(dict(halo=halo,total=len(s),all_below=sum(r["upper"]<1 for r in s),
                          one_above=sum(r["lower"]>=1 for r in s),min_upper=min(r["upper"] for r in s),
                          max_upper=max(r["upper"] for r in s),gap=max(r["upper"]-r["lower"] for r in s)))
    write_csv(out/"summary.csv",stats)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
