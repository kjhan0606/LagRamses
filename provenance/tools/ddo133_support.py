"""Pressure-supported background and bounded rotating halo on the 54 strong cases."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_constraint import constrained
from ddo133_fourfold import (R, D90, RESULTS, OUTER, NATIVE, forces, solve, operators,
                             grid, TASKS, MESHES, radio, LIGHT, write_csv)

PRESSURE=(0.,64.,128.)


def fit(v, B, e4, operator, delta):
    # Four basis functions for a potential with complex constant and R^2 terms.
    rhs=np.zeros((6,2,5),complex)
    rhs[:,:,0]=B[2].T
    for j,(k,c) in enumerate(((0,1),(0,1j),(2,1),(2,1j)),1):
        rhs[:,:,j]=(R/R[-1])[:,None]**k/R[:,None]*np.array([-k,-2j])*c
    omega=v/R
    z=.5*omega+2j*(omega-10.)
    slope=np.gradient(v,R,edge_order=2)+omega
    matrix=np.stack([np.stack([z,-2*omega],-1),np.stack([slope,z],-1)],-2)
    sol=np.linalg.solve(matrix,rhs)
    def project(forcing):
        return solve(v,2,*forcing,10.,.5)[1]
    design=np.stack([project(rhs[:,:,j].T) for j in range(1,5)],axis=1)
    ext=rhs*R[:,None,None]
    ext[:,:,0]=0.
    # Reserve the m=4 velocity amplitude in every ring before fitting m=2.
    remaining=1-e4/.2
    assert remaining.min()>0
    lo,hi,_,peak,a,b,c,d=constrained(operator@design,operator@delta,v,
                                      sol/remaining[:,None,None],ext)
    # Independent replay of the named oval and tide in physical units.
    ct=complex(c,d)
    fr=-2*ct*R/R[-1]**2
    ft=-2j*(complex(a,b)+ct*(R/R[-1])**2)/R
    _,y,amp,_=solve(v,2,B[2][0]+fr,B[2][1]+ft,10.,.5)
    actual=np.linalg.norm(operator@(delta+project(B[2])-y))
    strength=np.max(np.hypot(abs(fr),abs(ft))*R/v**2)
    np.testing.assert_allclose([actual,strength],[hi,peak],atol=1.e-9,rtol=0)
    assert np.max(amp+e4)<=.2+1.e-9 and strength<=.1+1.e-9
    return dict(lower=lo/D90,upper=hi/D90,amp=max(amp+e4),strength=strength,a=a,b=b,c=c,d=d)


def response(v,F):
    _,two,e2,k=solve(v,2,*F[2],10.,.5)
    four,_,e4,_=solve(v,4,*F[4],10.,.5)
    return two+four,e4,min(k)>0 and max(e2+e4)<.2


def run(base,images,out):
    with (RESULTS/"ddo133_fourcheck_1754012/products/minima.csv").open() as f:
        chosen=[r for r in csv.DictReader(f) if float(r["free5"])>=1]
    assert len(chosen)==54
    sky,f,_,_=radio(images,"robust")
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    ops=list(operators(sky[f>0],f[f>0],p3,1))
    rows=[]
    for index,t in enumerate(chosen):
        task=int(t["task"])
        ml,i=TASKS[task]
        assert i==1 and float(t["pattern"])==10 and float(t["drag"])==.5
        light,gas=t["light"],t["gas"]
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as z:
            labels,h=grid(float(z[light+"_mass"]),ml,"assigned")
            j=labels.index((t["halo"],float(t["ds"]),float(t["dc"])))
            for mesh,(box,n) in MESHES.items():
                key=f"{light}_{gas}_{mesh}_"
                (q,Q),(b,B)=[forces(z[key+m+"_plane"],box/n,z[key+m+"_mean"][1]) for m in ("q","g")]
                for support in PRESSURE:
                    v=np.sqrt(b*R+h[j,NATIVE[OUTER]]-support)
                    u=np.sqrt(q*R-support)
                    assert np.isfinite(v+u).all()
                    y,_,okq=response(u,Q)
                    x,e4,okh=response(v,B)
                    for beam,_,_,op in ops:
                        rec=dict(index=index,halo=t["halo"],mesh=mesh,beam=beam,support=support,
                                 weak=int(okq and okh),spherical=np.linalg.norm(op@(y-x))/D90)
                        vals=fit(v,B,e4,op,y-x) if rec["weak"] else dict.fromkeys(
                            ("lower","upper","amp","strength","a","b","c","d"))
                        rows.append(dict(**rec,**vals))
    summary=[]
    for family in ("nfw","dc14"):
        ids=[i for i,t in enumerate(chosen) if t["halo"]==family]
        for support in PRESSURE:
            sample=[]
            for i in ids:
                g=[r for r in rows if r["index"]==i and r["support"]==support]
                assert len(g)==6
                if not support:
                    assert all(r["weak"] for r in g)
                    np.testing.assert_allclose(min(r["spherical"] for r in g),float(chosen[i]["free5"]),atol=1.e-10,rtol=0.)
                if all(r["weak"] for r in g):
                    sample.append([min(r[k] for r in g) for k in ("spherical","lower","upper")])
            m=np.array(sample).reshape(-1,3)
            summary.append(dict(halo=family,support=support,total=len(ids),weak=len(m),
                spherical=sum(m[:,0]>=1),guaranteed=sum(m[:,1]>=1),possible=sum(m[:,2]>=1),
                best=max(m[:,2],default=None),median=np.median(m[:,2]) if len(m) else None))
    out.mkdir()
    write_csv(out/"selected.csv",[dict(index=i,**row) for i,row in enumerate(chosen)])
    write_csv(out/"fits.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
