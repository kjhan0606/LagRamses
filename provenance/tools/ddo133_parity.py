"""DDO 133 density parity and odd gravitational modes under a common pattern speed."""
import json
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates
from ddo133_maps import radio,LIGHT,axes,positions,INCLINATION_DEG,CENTER,CASES
from ddo133_phase import UNIT,FACT,P
from ddo133_timescan import (Path,sys,np,measure,read,grid,TASKS,KPC,sample,A,DI,
                              write_csv,get_context,RINGS,smooth,evolve)


def density(images):
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    rows=[]
    for gas in ("robust","natural"):
        sky,mass,_,_=radio(images,gas)
        for origin,pa in CASES:
            x,y=positions(sky,p3 if origin=="p3" else CENTER,axes(INCLINATION_DEG,pa))
            r=np.hypot(x,y)
            phi=np.arctan2(y,x)
            z=[]
            for a in RINGS:
                take=(r>=a-5.5)&(r<a+5.5)
                wt=mass[take]
                assert wt.sum()>0
                row=[]
                for m in range(1,6):
                    c=2*(wt@np.exp(-1j*m*phi[take]))/wt.sum()
                    rows.append(dict(gas=gas,origin=origin,pa=pa,ring=a,m=m,real=c.real,imag=c.imag))
                    row.append(c)
                z.append(row)
            z=np.array(z)
            print("HI",gas,origin,pa,*np.linalg.norm(z,axis=0),flush=True)
    return rows


def modes(plane):
    g,even=sample(plane,A*KPC,32/512)
    pos=A[:,None]*KPC*UNIT[:,None,:]/(32/512)+(plane.shape[-1]-1)/2
    assert pos.min()>=0 and pos.max()<=plane.shape[-1]-1
    x,y=[map_coordinates(v,pos,order=1,cval=np.nan)*FACT for v in plane]
    f=np.stack((x*UNIT[0]+y*UNIT[1],y*UNIT[0]-x*UNIT[1]))
    F={m:2*(f*np.exp(-1j*m*P)).mean(-1) for m in range(1,6)}
    for m in even:
        np.testing.assert_allclose(even[m],F[m],atol=1e-11,rtol=0)
    return g,F


def run(job):
    law,h,forces,fit,w,kind=job
    g,F=forces
    coeff={"even":(0,0),"odd35":(0,1),"full":(1,1),"reverse":(-1,-1)}[kind]
    field={m:c*(1 if m%2==0 else coeff[int(m>1)]) for m,c in F.items()}
    hist=[]
    for v,s in evolve(A,128,g,field,h,smooth(*fit,w),1.,12,True,min_steps=72):
        assert np.isfinite(v).all()
        hist.append((dict(law=law,width=w,kind=kind,**s),v))
    return hist


def main(base,images,out):
    obs=density(images)
    fit=measure(images)
    assert TASKS[5]==(.3,CASES.index(("p3",20)))
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        fields={k:modes(data[f"extended_robust_fine_{k}_plane"]) for k in ("q","g")}
    j=labels.index(("dc14",-.15,-.11))
    jobs=[(law,h[idx,DI],fields[k],fit,w,kind) for law,idx,k in (("q",0,"q"),("d",j,"g"))
          for w in (11.,16.5) for kind in ("even","odd35","full","reverse")]
    with get_context("spawn").Pool(4) as pool:
        histories=pool.map(run,jobs,chunksize=1)
    audit=[]; rings=[]; values={}
    for hist in histories:
        for r,v in hist:
            audit.append(r)
            key={k:r[k] for k in ("law","width","kind","myr")}
            values[tuple(key.values())]=v
            rings.extend(dict(**key,ring=a,real=z.real,imag=z.imag) for a,z in zip(RINGS,v,strict=True))
    assert len(values)==192
    old=read(base/"ddo133_timescan_1754315/products/rings.csv")
    norm=np.linalg.norm
    rows=[]
    for w in (11.,16.5):
        for t in range(10,121,10):
            def v(l,k): return values[l,w,k,t]
            def gap(k): return v("q",k)-v("d",k)
            errors=[]
            for l in ("q","d"):
                prior=[r for r in old if r["law"]==l and r["opened"]=="False" and
                       float(r["width"])==w and float(r["myr"])==t]
                np.testing.assert_array_equal([float(r["ring"]) for r in prior],RINGS)
                np.testing.assert_allclose(v(l,"even"),[complex(float(r["real"]),float(r["imag"])) for r in prior],rtol=0,atol=1e-10)
                errors.append(norm(v(l,"full")-v(l,"reverse")))
            assert max(errors)<1e-8
            row=dict(width=w,myr=t,even=norm(gap("even")),full=norm(gap("full")),
                     change=norm(gap("full")-gap("even")),without_m1=norm(gap("odd35")-gap("even")),
                     q_change=norm(v("q","full")-v("q","even")),d_change=norm(v("d","full")-v("d","even")),
                     symmetry=max(errors))
            rows.append(row)
            if t%30==0: print(*row.values())
    out.mkdir()
    for name,table in (("audit",audit),("rings",rings),("density",obs),("changes",rows)):
        write_csv(out/(name+".csv"),table)
    print("symmetry",max(r["symmetry"] for r in rows),"depth",max(r["depth"] for r in audit))
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
