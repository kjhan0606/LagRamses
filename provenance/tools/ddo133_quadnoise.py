"""Blind-age paired injections for monopole-matched spherical and quadrupolar halos."""
from multiprocessing import get_context
from ddo133_shellcenter import (json,Path,np,sys,transfer,cov,mix_spectra,meta,noise,folder,
    tracer,offsets,start,fit,inc,read,A,write_csv,smooth,evolve,map_coordinates,prepare,axes,INCLINATION_DEG)
from ddo133_quadrupole import basis,fit as fit_density,KPC,solve
NAMES=("q","sphere","one","four")
AGES=(35,60,85)

def tracks(job):
    k,q,d,base=job
    mono,F=q[-1]
    g,N=d[-1]
    r=A*KPC
    e,v,den=solve(r,g*r,np.sqrt(mono*r),False)
    assert e==0 and min(den)>0
    h=v*v-g*r
    fields=[(mono,F,h*0),(g,N,h)]
    old=read(base/"ddo133_quadrupole_1754656/products/quadrupoles.csv")
    checks=[]
    for n in (1,4):
        B=basis(r,den,n)
        x=fit_density(B,F[2]-N[2])
        if k==0:
            vals=[complex(float(z["real"]),float(z["imag"])) for z in old if int(z["view"])==0 and int(z["zones"])==n]
            np.testing.assert_allclose(x,vals,atol=1e-10,rtol=0)
        delta=B@x
        for i,z in enumerate(x):
            checks.append(dict(view=k,zones=n,zone=i,real=z.real,imag=z.imag,contrast=abs(z),
                peak_fraction=max(np.linalg.norm(delta,axis=0)/mono)))
        field=N.copy()
        field[2]=N[2]+delta
        fields.append((g,field,h))
    return inject(k,q,base,fields,NAMES),checks


def inject(k,q,base,fields,names,ages=AGES,cadence=2):
    assert len(fields)==len(names)>=2 and names[:2]==("q","sphere")
    assert len(ages)==3 and ages[1]==60
    shift=axes(INCLINATION_DEG,20)@np.array(json.loads(Path("geometry.json").read_text())["p3_to_iorio_EN_arcsec"])
    if k==0: shift*=0
    vel=[]
    for g,field,halo in fields:
        seq={}
        for uv,s in evolve(A,128,g,field,halo,smooth(*q[2],11.),1.,12,True,min_steps=72,
                            samples_per_block=cadence,projector=lambda u,v:np.stack([u,v])):
            assert s["depth"]==0 and np.isfinite(uv).all()
            if s["myr"]%10==0 or s["myr"] in ages:
                seq[s["myr"]]=uv
        assert set(seq)==set(range(10,121,10)).union(ages)
        vel.append(seq)
    prior="ddo133_shellnoise_1754630" if k==0 else "ddo133_shellcenter_1754644"
    saved={}
    with np.load(base/prior/"products/recoveries.npz") as old:
        for tag,rec in zip(("NA","R"),meta["files"],strict=True):
            image,center=tracer(tag,folder)
            f=map_coordinates(image,offsets+np.array(center)[:,None,None],order=1)
            W,r,t=transfer(cov(rec))
            x,y=r*np.cos(t)-shift[0],r*np.sin(t)-shift[1]
            r,t=np.hypot(x,y),np.arctan2(y,x)
            keep=(r>=A[0])&(r<=A[-1])
            weight=W@keep.astype(float)
            assert weight.min()>.99
            W=W[:,keep].multiply((1/weight)[:,None]).tocsr()
            t=t[keep]
            coords=np.stack((r[keep]-A[0],1+np.mod(t,2*np.pi)*128/(2*np.pi)))
            ref=np.empty((len(names),12,6,7)); trials=np.empty((len(names),3,144,6,7))
            pieces=list(noise(folder/"noise_cubes"/rec["file"]))
            for i,track in enumerate(vel):
                for age,uv in track.items():
                    u,v=[map_coordinates(np.pad(a,((0,0),(1,1)),mode="wrap"),coords,order=1,cval=np.nan) for a in uv]
                    signal=mix_spectra(np.sin(inc)*(u*np.sin(t)+v*np.cos(t)),W,f)
                    if age%10==0:
                        ref[i,int(age//10)-1]=fit(signal[None],f,start)[0]
                    if age in ages:
                        trials[i,ages.index(age)]=np.concatenate([fit(chunk+signal,f,start) for a in pieces for chunk in np.split(a,6)])
                print(k,tag,names[i],flush=True)
            np.testing.assert_allclose(ref[:2],old[tag+"_ref"],atol=1e-8,rtol=0)
            np.testing.assert_allclose(trials[:2,1],old[tag+"_trials"],atol=1e-8,rtol=0)
            saved[f"{tag}_{k}_ref"]=ref
            saved[f"{tag}_{k}_trials"]=trials
    return saved

def main(base,out):
    jobs,_=prepare(base,folder)
    selected=[]
    for k in (0,9):
        q,d=[row for row in jobs if row[0]==k][:2]
        assert q[4][0]=="qumond" and d[4][0]=="nfw"
        selected.append((k,q,d,base))
    with get_context("spawn").Pool(2) as pool:
        result=pool.map(tracks,selected)
    out.mkdir()
    write_csv(out/"fits.csv",[r for _,tab in result for r in tab])
    np.savez_compressed(out/"mock.npz",ages=AGES,names=NAMES,**result[0][0],**result[1][0])

if __name__=="__main__":
    main(*map(Path,sys.argv[2:]))
