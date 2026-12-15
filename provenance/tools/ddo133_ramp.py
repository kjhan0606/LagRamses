"""Separate a time shift from the imprint of a slower linear forcing ramp."""
from ddo133_timescan import (Path,sys,np,measure,read,grid,TASKS,KPC,sample,A,DI,
                              write_csv,get_context,track,RINGS)
from itertools import product

def main(base,images,out):
    fit=measure(images)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        fields={k:sample(data[f"extended_robust_fine_{k}_plane"],A*KPC,32/512) for k in ("q","g")}
    j=labels.index(("dc14",-.15,-.11))
    jobs=[(law,h[idx,DI],fields[k],fit,w,b,ramp) for law,idx,k in (("q",0,"q"),("d",j,"g"))
          for w,b,ramp in product((11.,16.5),(False,True),(10,20,40))]
    with get_context("spawn").Pool(4) as pool:
        tracks=pool.map(track,jobs,chunksize=1)
    values={}; audit=[]; rings=[]
    prior=read(base/"ddo133_timescan_1754315/products/rings.csv")
    for i in range(0,len(prior),6):
        block=prior[i:i+6]
        np.testing.assert_array_equal([float(r["ring"]) for r in block],RINGS)
        r=block[0]
        values[r["law"],float(r["width"]),r["opened"]=="True",5,float(r["myr"])]=np.array(
            [complex(float(z["real"]),float(z["imag"])) for z in block])
    for job,hist in zip(jobs,tracks,strict=True):
        ramp=job[-1]
        for r,v in hist:
            audit.append(dict(ramp=ramp,**r))
            key=dict(law=r["law"],width=r["width"],opened=r["opened"],ramp=ramp,myr=r["myr"])
            values[tuple(key.values())]=v
            rings.extend(dict(**key,ring=a,real=z.real,imag=z.imag) for a,z in zip(RINGS,v,strict=True))
    assert len(values)==2304
    rows=[]
    norm=np.linalg.norm
    for law,w,b,ramp in product("qd",(11.,16.5),(False,True),(5,10,20,40)):
        other="q" if law=="d" else "d"
        for mode,t in (("elapsed",60.),("equal_integral",57.5+ramp/2)):
            v=values[law,w,b,ramp,t]
            ref=values[law,w,b,5,60.]
            d,u=min((norm(v-values[other,w,b,ramp,s]),s) for s in np.arange(ramp,181,2.5))
            rows.append(dict(source=law,width=w,opened=b,ramp=ramp,mode=mode,time=t,
                reference_shift=norm(v-ref),paired=norm(v-values[other,w,b,ramp,t]),
                distance=d,nearest=u,integral=u-ramp/2,
                boundary=norm(values[other,w,b,ramp,u]-values[other,w,not b,ramp,u])))
    out.mkdir()
    for name,table in (("audit",audit),("rings",rings),("matches",rows)):
        write_csv(out/(name+".csv"),table)
    print("max depth",max(r["depth"] for r in audit))
    for law,mode,ramp in product("qd",("elapsed","equal_integral"),(5,10,20,40)):
        group=[r for r in rows if (r["source"],r["mode"],r["ramp"])==(law,mode,ramp)]
        print(law,mode,ramp,*["%.5f-%.5f"%(min(r[k] for r in group),max(r[k] for r in group))
               for k in ("reference_shift","distance","nearest","integral","boundary")])
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
