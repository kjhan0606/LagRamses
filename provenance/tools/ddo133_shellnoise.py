"""Recover third harmonics from nonlinear, monopole-matched spectral injections."""
from ddo133_beamline import (transfer,cov,mix_spectra,meta,noise,folder,tracer,offsets,start,fit,inc)
from ddo133_parity import (Path,sys,np,read,A,write_csv,RINGS,smooth,evolve,modes,measure)
from scipy.ndimage import map_coordinates

def velocities(base):
    fitdata=measure(folder)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        fields=[modes(data[f"extended_robust_fine_{m}_plane"]) for m in ("q","g")]
    src=base/"ddo133_shellflow_1754603/products"
    prior=read(src/"coeff.csv")
    halo=np.array([float(r["halo_v2"]) for r in read(src/"profiles.csv") if r["view"]=="0" and r["law"]=="positive"])
    assert halo.shape==A.shape
    allv=[]
    for law,(g,F),h in zip(("q","positive"),fields,(halo*0,halo)):
        ref=[z for z in prior if z["view"]=="0" and z["exchange"]=="False" and z["law"]==law]
        truth=np.array([complex(float(z["c3r"]),float(z["c3i"])) for z in ref]).reshape(12,6)
        phi=np.arange(128)*np.pi/64
        track=[]
        for i,(vel,s) in enumerate(evolve(A,128,g,F,h,smooth(*fitdata,11.),1.,12,True,
                                min_steps=72,projector=lambda u,v:np.stack([u,v]))):
            u,v=vel[:,np.searchsorted(A,RINGS)]
            los=np.sin(inc)*(u*np.sin(phi)+v*np.cos(phi))
            np.testing.assert_allclose(2*(los*np.exp(-3j*phi)).mean(1),truth[i],atol=1e-10,rtol=0)
            track.append(vel)
        allv.append(track)
    return np.array(allv)

def classify(tag,ref,trials):
    x=np.column_stack((np.ones(6),np.log(RINGS/132)))
    P=np.eye(6)-x@np.linalg.pinv(x)
    rows=[]
    for label,mat in (("full",np.eye(6)),("local",P)):
        y=mat@ref[...,3:5]
        z=mat@trials[...,3:5]
        for mode,lib in (("same",y[:,5:6]),("free",y)):
            # [input law, placement, candidate law, candidate age]
            d=np.linalg.norm(z[:,:,None,None]-lib,axis=(-2,-1)).min(axis=-1)
            assert d.shape==(2,144,2) and np.isfinite(d).all()
            for i,law in enumerate(("q","positive")):
                margin=d[i,:,1-i]-d[i,:,i]
                dist=np.linalg.norm(y[i,5]-lib[1-i],axis=(-2,-1)).min()
                correct=(margin>0).reshape(4,36)
                row=dict(tag=tag,metric=label,age=mode,source=law,distance=dist,
                         correct=int(correct.sum()),margin=np.median(margin),
                         **{f"corner{k}":int(c.sum()) for k,c in enumerate(correct)})
                rows.append(row)
                print(*row.values(),flush=True)
    return rows

def main(base,out):
    vel=velocities(base)
    assert vel.shape==(2,12,2,147,128)
    data={}; rows=[]
    for tag,record in zip(("NA","R"),meta["files"],strict=True):
        image,center=tracer(tag,folder)
        f=map_coordinates(image,offsets+np.array(center)[:,None,None],order=1)
        W,r,t=transfer(cov(record))
        keep=(r>=A[0])&(r<=A[-1])
        weight=W@keep.astype(float)
        print(tag,"max omitted beam fraction",1-weight.min(),flush=True)
        assert weight.min()>.99
        W=W[:,keep].multiply((1/weight)[:,None]).tocsr()
        t=t[keep]
        coords=np.stack((r[keep]-A[0],1+np.mod(t,2*np.pi)*128/(2*np.pi)))
        ref=np.empty((2,12,6,7))
        trials=np.empty((2,144,6,7))
        pieces=list(noise(folder/"noise_cubes"/record["file"]))
        for i,track in enumerate(vel):
            for j,uv in enumerate(track):
                u,v=[map_coordinates(np.pad(a,((0,0),(1,1)),mode="wrap"),coords,order=1,cval=np.nan) for a in uv]
                los=np.sin(inc)*(u*np.sin(t)+v*np.cos(t))
                signal=mix_spectra(los,W,f)
                ref[i,j]=fit(signal[None],f,start)[0]
                if j==5:
                    trials[i]=np.concatenate([fit(chunk+signal,f,start) for a in pieces for chunk in np.split(a,6)])
        data[tag+"_ref"]=ref
        data[tag+"_trials"]=trials
        data[tag+"_weight"]=weight
        rows.extend(classify(tag,ref,trials))
    out.mkdir()
    write_csv(out/"scores.csv",rows)
    np.savez_compressed(out/"recoveries.npz",**data)
if __name__=="__main__":
    main(*map(Path,sys.argv[2:]))
