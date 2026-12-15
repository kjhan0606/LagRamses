"""Centre transfer with identical sky apertures, beams, brightness weights and noise."""
import json
from ddo133_shellnoise import (np,sys,Path,transfer,cov,mix_spectra,meta,noise,folder,tracer,
    offsets,start,fit,inc,read,A,write_csv,RINGS,smooth,evolve,map_coordinates)
from ddo133_morphgrid import prepare,axes,INCLINATION_DEG

def alternate(base):
    inputs,_=prepare(base,folder)
    jobs=[row for row in inputs if row[0]==9]
    src=base/"ddo133_shellflow_1754603/products"
    prior=read(src/"coeff.csv")
    halo=np.array([float(r["halo_v2"]) for r in read(src/"profiles.csv") if r["view"]=="9" and r["law"]=="positive"])
    vel=[]
    for name,j,h in (("q",0,halo*0),("positive",1,halo)):
        _,_,profile,_,label,_,(g,F)=jobs[j]
        assert (label[0]=="qumond")==bool(j==0)
        truth=[complex(float(z["c3r"]),float(z["c3i"])) for z in prior
               if z["view"]=="9" and z["exchange"]=="False" and z["law"]==name]
        phi=np.arange(128)*np.pi/64
        track=[]
        for i,(uv,s) in enumerate(evolve(A,128,g,F,h,smooth(*profile,11.),1.,12,True,min_steps=72,
                                 projector=lambda u,v:np.stack([u,v]))):
            u,v=uv[:,np.searchsorted(A,RINGS)]
            los=np.sin(inc)*(u*np.sin(phi)+v*np.cos(phi))
            np.testing.assert_allclose(2*(los*np.exp(-3j*phi)).mean(1),truth[6*i:6*i+6],rtol=0,atol=1e-10)
            track.append(uv)
        vel.append(track)
    return vel

def score(tag,refs,tests):
    X=np.column_stack((np.ones(6),np.log(RINGS/132)))
    rows=[]
    for metric,P in (("full",np.eye(6)),("local",np.eye(6)-X@np.linalg.pinv(X))):
        for source in ("p3","iorio"):
            test=P@tests[source][...,3:5]
            for name in ("p3","iorio","both"):
                lib=P@np.concatenate([refs[k][...,3:5] for k in refs if name in (k,"both")],axis=1)
                d=np.linalg.norm(test[:,:,None,None]-lib,axis=(-2,-1)).min(axis=-1)
                assert d.shape==(2,144,2) and np.isfinite(d).all()
                for i,law in enumerate(("q","positive")):
                    margin=d[i,:,1-i]-d[i,:,i]
                    counts=(margin>0).reshape(4,36).sum(1)
                    rows.append(dict(tag=tag,metric=metric,source=source,library=name,law=law,
                        correct=counts.sum(),median_margin=np.median(margin),median_nearest=np.median(d[i].min(1)),
                        **{f"corner{k}":n for k,n in enumerate(counts)}))
                print(tag,metric,source,name,rows[-2]["correct"],rows[-1]["correct"],flush=True)
    return rows

def main(base,out):
    parent=base/"ddo133_shellnoise_1754630/products"
    prev=read(parent/"scores.csv")
    vel=alternate(base)
    shift=axes(INCLINATION_DEG,20)@np.array(json.loads(Path("geometry.json").read_text())["p3_to_iorio_EN_arcsec"])
    rows=[]; saved={}
    with np.load(parent/"recoveries.npz") as old:
        for tag,rec in zip(("NA","R"),meta["files"],strict=True):
            image,center=tracer(tag,folder)
            f=map_coordinates(image,offsets+np.array(center)[:,None,None],order=1)
            W,r,t=transfer(cov(rec))
            x,y=r*np.cos(t)-shift[0],r*np.sin(t)-shift[1]
            r,t=np.hypot(x,y),np.arctan2(y,x)
            keep=(r>=A[0])&(r<=A[-1])
            weight=W@keep.astype(float)
            print(tag,"max omitted beam fraction",1-weight.min(),flush=True)
            assert weight.min()>.95
            W=W[:,keep].multiply((1/weight)[:,None]).tocsr()
            t=t[keep]
            coords=np.stack((r[keep]-A[0],1+np.mod(t,2*np.pi)*128/(2*np.pi)))
            ref=np.empty((2,12,6,7)); trials=np.empty((2,144,6,7))
            pieces=list(noise(folder/"noise_cubes"/rec["file"]))
            for i,track in enumerate(vel):
                for j,uv in enumerate(track):
                    u,v=[map_coordinates(np.pad(a,((0,0),(1,1)),mode="wrap"),coords,order=1,cval=np.nan) for a in uv]
                    signal=mix_spectra(np.sin(inc)*(u*np.sin(t)+v*np.cos(t)),W,f)
                    ref[i,j]=fit(signal[None],f,start)[0]
                    if j==5:
                        trials[i]=np.concatenate([fit(chunk+signal,f,start) for a in pieces for chunk in np.split(a,6)])
            saved.update({tag+"_ref":ref,tag+"_trials":trials,tag+"_weight":weight})
            rows.extend(score(tag,dict(p3=old[tag+"_ref"],iorio=ref),dict(p3=old[tag+"_trials"],iorio=trials)))
    baseline=[r for r in rows if r["source"]==r["library"]=="p3"]
    assert len(baseline)==8
    for r in baseline:
        z,=[z for z in prev if z["age"]=="free" and z["tag"]==r["tag"] and z["metric"]==r["metric"] and z["source"]==r["law"]]
        assert int(z["correct"])==r["correct"]
    out.mkdir()
    write_csv(out/"scores.csv",rows)
    np.savez_compressed(out/"recoveries.npz",**saved)
if __name__=="__main__":
    main(*map(Path,sys.argv[2:]))
