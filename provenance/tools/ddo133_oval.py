"""Sensitivity to two smooth m=2 potential shapes on the observed annulus."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtri
from ddo133_mode_forecast import (R,grid,TASKS,LIGHTS,GASES,OUTER,NATIVE,FACT,
                                 MESHES,projectors,modes,response,SINE,write_csv)
from ddo133_constraint import constrained
correlated=len(sys.argv)==4 and sys.argv[2]=="--pixel-correlation"
bounded=correlated or sys.argv[2:]==["--bounded"]
base=Path(sys.argv[1])
out=Path("products")
out.mkdir()
if correlated:
    from ddo133_pixelnoise import build,whiten
    build(sys.argv[3])
with open("forecast.csv") as f:
    old={(int(r["task"]),r["light"],r["gas"],r["mesh"],float(r["pattern"]),float(r["drag"]),
          r["beam"],r["halo"],float(r["ds"]),float(r["dc"])):r for r in csv.DictReader(f)}
if len(old)!=31104:
    raise ValueError("Missing paired forecast")

def fit(P,delta,V,fr,ft,speed,drag):
    # Phi = Re[(c0 + c2*(R/Rmax)^2) exp(2i phi)] in (km/s)^2.
    omega=V/R
    slope=np.gradient(V,R,axis=-1,edge_order=2)+omega
    z=drag*omega+2j*(omega-speed)
    matrix=np.stack([np.stack([z,-2*omega],-1),np.stack([slope,z],-1)],-2)
    rhs=[np.broadcast_to(np.array([fr,ft]).T,V.shape+(2,))]
    for power in (0,2):
        scale=(R/R[-1])**power/R
        for phase in (1,1j):
            rhs.append(np.broadcast_to(np.stack([-power*scale,-2j*scale],-1)*phase,V.shape+(2,)))
    sol=np.linalg.solve(matrix,np.stack(rhs,axis=-1))
    u,w=sol[:,:,0,:],sol[:,:,1,:]
    phi=np.arange(32)*np.pi/16
    los=SINE*np.real((u[...,None]*np.sin(phi)+w[...,None]*np.cos(phi))*np.exp(2j*phi))
    h=2*np.mean(los*np.exp(-3j*phi),axis=-1)
    y=np.concatenate([h.real,-h.imag],axis=1)
    direct=response(V,fr,ft,speed,drag)[0]
    np.testing.assert_allclose(y[:,:,0],direct,rtol=0,atol=1e-10)
    A=P@y[:,:,1:]
    d=delta@P.T
    ans=[np.linalg.norm(d,axis=-1)]
    for count in (2,4):
        X=A[:,:,:count]
        coeff=(np.linalg.pinv(X,rcond=1e-10)@d[...,None])[:,:,0]
        err=d-(X@coeff[...,None])[:,:,0]
        norm=np.linalg.norm(err,axis=1)
        if np.any(norm>ans[-1]+1e-8):
            raise ValueError("Nested fit worsened")
        ans.append(norm)
    pert=sol[:,:,:,0]+np.einsum("nrjk,nk->nrj",sol[:,:,:,1:],coeff)
    amp=np.max(np.linalg.norm(pert,axis=-1)/V,axis=-1)
    # Ratio of the external acceleration amplitude to the monopole.
    df=np.einsum("nrjk,nk->nrj",np.stack(rhs[1:],axis=-1),coeff)
    strength=np.max(np.linalg.norm(df,axis=-1)*R/V**2,axis=-1)
    return np.stack([*ans,amp,strength,*coeff.T],axis=1),A,d,sol,np.stack(rhs,axis=-1)

rows=[]
prior=np.load("modes.npz")
for task,(ml,i) in enumerate(TASKS):
    ops=[(beam,original,whiten(i,beam) if correlated else original)
         for beam,_,original in projectors(i)]
    with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as data:
        for light in LIGHTS:
            labels,h=grid(float(data[light+"_mass"]),ml,"assigned")
            for gas in GASES:
                for mesh,(box,n) in MESHES.items():
                    if bounded and mesh!="fine": continue
                    key=f"{light}_{gas}_{mesh}_"
                    b,br,bt=modes(data[key+"g_plane"],box/n,data[key+"g_mean"][1])
                    V=np.sqrt(b*R+h[1:,NATIVE[OUTER]])
                    for j,y in enumerate(prior[f"{task}_{key}"]):
                        speed,drag=(0.,5.,10.)[j//2],(.2,.5)[j%2]
                        for beam,original,P in ops:
                            fitrows,A,d,sol,rhs=fit(P,y[0]-y[1:],V,br,bt,speed,drag)
                            for ih,((halo,ds,dc),vals) in enumerate(zip(labels[1:],fitrows,strict=True)):
                                tag=task,light,gas,mesh,speed,drag,beam,halo,ds,dc
                                prev=old[tag]
                                baseline=np.linalg.norm(original@(y[0]-y[ih+1]))
                                if abs(baseline-float(prev["free_edge"]))>1e-10 or not np.isfinite(vals).all():
                                    raise ValueError(tag)
                                if prev["weak"]=="1":
                                    if bounded:
                                        force=rhs[ih].copy()
                                        force[:,:,0]=0.
                                        force*=R[:,None,None]
                                        result=constrained(A[ih],d[ih],V[ih],sol[ih],force)
                                        # Replay from the saved coefficients and the named halo.
                                        index=labels.index((halo,ds,dc))
                                        vc=np.sqrt(b*R+h[index,NATIVE[OUTER]])
                                        c0,c2=complex(*result[4:6]),complex(*result[6:8])
                                        fr=-2*c2*R/R[-1]**2
                                        ft=-2j*(c0+c2*(R/R[-1])**2)/R
                                        signal,peak,_=response(vc,br+fr,bt+ft,speed,drag)
                                        dist=np.linalg.norm(P@(y[0]-signal))
                                        strength=np.max(np.sqrt(abs(fr)**2+abs(ft)**2)*R/vc**2)
                                        np.testing.assert_allclose([dist,peak,strength],result[1:4],atol=1e-9,rtol=0)
                                        if peak>.2+1e-9 or strength>.1+1e-9 or dist>vals[0]+1e-9:
                                            raise ValueError(tag)
                                        if result[0]<vals[2]-1.e-4:
                                            raise ValueError("Below unconstrained optimum")
                                        rows.append(dict(zip("task light gas mesh pattern drag beam halo ds dc spherical both lower upper amp strength a0 b0 a2 b2".split(),[*tag,vals[0],vals[2],*result],strict=True)))
                                        continue
                                    rows.append(dict(zip("task light gas mesh pattern drag beam halo ds dc spherical oval both amp strength a0 b0 a2 b2".split(),[*tag,*vals],strict=True)))
write_csv(out/"sensitivity.csv",rows)
if bounded:
    if len(rows)!=6408:
        raise ValueError(len(rows))
    print("max distance bracket",max(x["upper"]-x["lower"] for x in rows))
    for beam in ("robust","natural"):
        for family in ("nfw","dc14"):
            pick=[r for r in rows if r["beam"]==beam and r["halo"]==family]
            a=np.array([[x[k] for k in ("spherical","both","lower","upper")] for x in pick])/(2*ndtri(.9))
            print(beam,family,len(pick),"medians",np.median(a,axis=0),"range",min(a[:,2]),max(a[:,3]),
                  "at 0.2",sum(a[:,2]>=.2),sum(a[:,3]>=.2),"at 0.5",sum(a[:,2]>=.5),sum(a[:,3]>=.5))
    sys.exit(0)
for beam in ("robust","natural"):
    for halo in ("nfw","dc14"):
        picked=[x for x in rows if x["mesh"]=="fine" and x["beam"]==beam and x["halo"]==halo]
        mild=[x for x in picked if x["amp"]<.2 and x["strength"]<.1]
        for subset in (picked,mild):
            print(beam,halo,len(subset))
            if subset:
                a=np.array([[x[k] for k in ("spherical","oval","both")] for x in subset])
                print("sigma90 medians",np.median(a,axis=0)/(2*ndtri(.9)),"both max",max(a[:,2])/(2*ndtri(.9)))
                print("median strength",np.median([x["strength"] for x in subset]))
