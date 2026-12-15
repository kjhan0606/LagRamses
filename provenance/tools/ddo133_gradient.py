"""Common DDO 133 potential at fixed support and at HI-derived density gradients."""
from pathlib import Path
import csv
import sys
import json
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_commonoval import minimax,real
from ddo133_maps import positions,axes,INCLINATION_DEG,RADII,KPC
from ddo133_support import (R,D90,RESULTS,OUTER,NATIVE,forces,solve,operators,grid,TASKS,
                           MESHES,radio,LIGHT,write_csv,PRESSURE,response)


def profiles(images,p3):
    rows,slopes,models=[],[],{}
    nodes=RADII[OUTER]
    np.testing.assert_allclose(R,nodes*KPC)
    for gas in ("robust","natural"):
        sky,mass,_,_=radio(images,gas)
        r=np.hypot(*positions(sky,p3,axes(INCLINATION_DEG,20)))
        rings=np.arange(88.,188.,11.)
        edges=np.r_[rings-5.5,rings[-1]+5.5]
        area=np.pi*np.diff((edges*KPC)**2)
        density=np.histogram(r,edges,weights=mass)[0]/area
        assert np.all(density>0)
        for a,s in zip(rings,density):
            rows.append(dict(gas=gas,radius_arcsec=a,sigma_msun_kpc2=s))
        models[gas]={str(a):np.full(6,a) for a in PRESSURE}
        for pad in (0,2):
            keep=(rings>=nodes.min()-11*pad)&(rings<=nodes.max()+11*pad)
            for degree in (1,2):
                key=f"pad{pad}_deg{degree}"
                x=np.log(rings[keep]/132.)
                y=np.log(density[keep])
                fit=np.polyfit(x,y,degree)
                p=-np.polyval(np.polyder(fit),np.log(nodes/132.))
                models[gas][key]=64*p
                slopes.append(dict(gas=gas,profile=key,n=len(y),rms_ln=np.std(y-np.polyval(fit,x)),
                                   **{f"p{int(a)}":b for a,b in zip(nodes,p)}))
    return models,rows,slopes


def blocks(v,B,e4):
    rhs=np.zeros((6,2,5),complex)
    rhs[:,:,0]=B[2].T
    for j,(power,c) in enumerate(((0,1),(0,1j),(2,1),(2,1j)),1):
        rhs[:,:,j]=100*(R/R[-1])[:,None]**power/R[:,None]*np.array([-power,-2j])*c
    omega=v/R
    freq=.5*omega+2j*(omega-10.)
    M=np.stack([np.stack([freq,-2*omega],-1),
                np.stack([np.gradient(v,R,edge_order=2)+omega,freq],-1)],-2)
    vel=real(np.linalg.solve(M,rhs))/((.2-e4)*v)[:,None,None]
    force=real(rhs[:,:,1:])*(R/(.1*v**2))[:,None,None]
    design=np.stack([solve(v,2,*rhs[:,:,k].T,10.,.5)[1] for k in range(1,5)],axis=1)
    return design,list(zip(vel[:,:,1:],vel[:,:,0]))+list(zip(force,np.zeros((6,4))))


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(base,images,out):
    parent=RESULTS/"ddo133_support_1754018/products"
    chosen=read(parent/"selected.csv")
    strong={int(t["index"]) for t in read(RESULTS/"ddo133_commonoval_1754025/products/common.csv")
            if float(t["lower"])>=1}
    ref={(int(t["index"]),t["mesh"],t["beam"],t["support"]):t for t in read(parent/"fits.csv")}
    assert len(chosen)==54 and len(strong)==6 and len(ref)==972
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    models,annuli,slopes=profiles(images,p3)
    sky,f,_,_=radio(images,"robust")
    ops=list(operators(sky[f>0],f[f>0],p3,1))
    rows=[]
    for t in chosen:
        index=int(t["index"])
        task=int(t["task"])
        ml,i=TASKS[task]
        light,gas=t["light"],t["gas"]
        assert i==1
        planes=[]
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as z:
            labels,h=grid(float(z[light+"_mass"]),ml,"assigned")
            j=labels.index((t["halo"],float(t["ds"]),float(t["dc"])))
            for mesh,(box,n) in MESHES.items():
                key=f"{light}_{gas}_{mesh}_"
                planes.append((mesh,*[forces(z[key+m+"_plane"],box/n,z[key+m+"_mean"][1]) for m in ("q","g")]))
        for name,A in models[gas].items():
            signals,caps,checks=[],[],[]
            row=dict(index=index,halo=t["halo"],gas=gas,previous=int(index in strong),profile=name,
                     valid=0,spherical_min=None,lower=None,upper=None,a=None,b=None,c=None,d=None)
            rows.append(row)
            for mesh,(q,Q),(b,B) in planes:
                v2=b*R+h[j,NATIVE[OUTER]]-A
                if min(v2)<=0 or min(q*R-A)<=0:
                    break
                v=np.sqrt(v2)
                y,_,okq=response(np.sqrt(q*R-A),Q)
                x,e4,okh=response(v,B)
                if not (okq and okh):
                    break
                design,limits=blocks(v,B,e4)
                caps.extend(limits)
                for beam,_,_,op in ops:
                    d=op@(y-x)/D90
                    if not name.startswith("pad"):
                        tag=(index,mesh,beam,name)
                        assert abs(np.linalg.norm(d)-float(ref[tag]["spherical"]))<1.e-9
                    signals.append((op@design/D90,-d))
                    checks.append((op,v,y,B))
            if len(signals)!=6:
                assert name.startswith("pad")
                continue
            coeff,lo,hi=minimax(signals,caps)
            c0,c2=complex(*coeff[:2]),complex(*coeff[2:])
            fr=-2*c2*R/R[-1]**2
            ft=-2j*(c0+c2*(R/R[-1])**2)/R
            replay=[]
            for op,v,y,B in checks:
                pert={2:B[2]+np.stack((fr,ft)),4:B[4]}
                x,e4,_=response(v,pert)
                e2=solve(v,2,*pert[2],10.,.5)[2]
                assert max(np.hypot(abs(fr),abs(ft))*R/v**2)<=.1+1.e-9 and max(e2+e4)<=.2+1.e-9
                replay.append(np.linalg.norm(op@(y-x))/D90)
            assert abs(max(replay)-hi)<1.e-9
            row.update(valid=1,spherical_min=min(np.linalg.norm(d) for _,d in signals),
                       lower=lo,upper=hi,a=coeff[0],b=coeff[1],c=coeff[2],d=coeff[3])
    summary=[]
    for family in ("nfw","dc14"):
        for name in models["robust"]:
            g=[r for r in rows if r["halo"]==family and r["profile"]==name and r["valid"]]
            summary.append(dict(halo=family,profile=name,valid=len(g),
                spherical=sum(r["spherical_min"]>=1 for r in g),
                above=sum(r["lower"]>=1 for r in g),possible=sum(r["upper"]>=1 for r in g),
                prev_valid=sum(r["previous"] for r in g),
                prev_above=sum(r["previous"] and r["lower"]>=1 for r in g),
                best=max((r["upper"] for r in g),default=None)))
    out.mkdir()
    for label,table in (("annuli",annuli),("slopes",slopes),("fits",rows),("summary",summary)):
        write_csv(out/(label+".csv"),table)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
