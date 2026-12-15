"""Resolve both time limits of the DDO 133 age comparison without time interpolation."""
from ddo133_age import (Path,sys,np,smooth,measure,read,RINGS,grid,TASKS,evolve,KPC,
                         DENSE,sample,write_csv,A,DI,get_context)

def track(args):
    law,h,forces,fitdata,w,op,*ramp=args
    history=[]
    for v,s in evolve(A,128,*forces,h,smooth(*fitdata,w),1.,18,True,min_steps=72,
                      reservoir=op,samples_per_block=4,ramp_myr=ramp[0] if ramp else 5.):
        assert s["nominal"]*10==72*s["myr"] and np.isfinite(v).all()
        history.append((dict(law=law,width=w,opened=op,**s),v))
    return history

def main(base,images,out):
    fit=measure(images)
    np.testing.assert_array_equal(DENSE[DI],A)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        fields={k:sample(data[f"extended_robust_fine_{k}_plane"],A*KPC,32/512) for k in ("q","g")}
    j=labels.index(("dc14",-.15,-.11))
    jobs=[(law,h[idx,DI],fields[k],fit,w,b) for law,idx,k in (("q",0,"q"),("d",j,"g"))
          for w in (11.,16.5) for b in (False,True)]
    with get_context("spawn").Pool(4) as pool:
        tracks=pool.map(track,jobs)
    audit=[]; rings=[]; values={}
    for hist in tracks:
        for row,v in hist:
            audit.append(row)
            key=tuple(row[k] for k in ("law","width","opened","myr"))
            values[key]=v
            for a,z in zip(RINGS,v,strict=True):
                rings.append(dict(zip(("law","width","opened","myr"),key),ring=a,real=z.real,imag=z.imag))
    assert len(values)==576
    ref=base/"ddo133_age_1754249/products"
    prior=read(ref/"rings.csv")
    checked=0
    for r in read(ref/"audit.csv"):
        if r["law"]=="qumond": law="q"
        elif (r["law"],float(r["ds"]),float(r["dc"]))==labels[j]: law="d"
        else: continue
        old=[z for z in prior if z["index"]==r["index"]]
        np.testing.assert_array_equal([float(z["ring"]) for z in old],RINGS)
        v=values[law,float(r["width"]),r["opened"]=="True",float(r["myr"])]
        np.testing.assert_allclose(v,[complex(float(z["real"]),float(z["imag"])) for z in old],atol=1e-11,rtol=0)
        checked+=1
    assert checked==96
    norm=np.linalg.norm
    rows=[]
    for (law,w,b,t),v in values.items():
        other="q" if law=="d" else "d"
        for cut in (0,1):
            def size(x): return norm(x[cut:6-cut])
            def best(times):
                return min((size(v-values[other,w,b,u]),u) for u in times)
            old,ot=best(range(10,121,10))
            finer,ft=best(np.arange(10,121,2.5))
            new,nt=best(np.arange(5,181,2.5))
            assert new<=finer<=old
            rows.append(dict(source=law,width=w,opened=b,myr=t,rings=6-2*cut,
                 paired=size(v-values[other,w,b,t]),old=old,old_time=ot,finer=finer,finer_time=ft,
                 extended=new,extended_time=nt,source_boundary=size(v-values[law,w,not b,t]),
                 match_boundary=size(values[other,w,b,nt]-values[other,w,not b,nt])))
    out.mkdir()
    for name,table in (("audit",audit),("rings",rings),("matches",rows)):
        write_csv(out/(name+".csv"),table)
    print("reproduced",checked,"max depth",max(r["depth"] for r in audit))

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
