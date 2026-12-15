"""Do evolved tracer annuli recover the input H I morphology after beam smoothing?"""
from scipy.signal import fftconvolve
from ddo133_weights import covariances
from ddo133_parity import (Path,sys,np,measure,read,grid,TASKS,A,DI,axes,INCLINATION_DEG,
                            write_csv,get_context,RINGS,smooth,evolve,modes,map_coordinates)

def projector(rot=None):
    x,y=np.mgrid[-210:211,-210:211]
    radius=np.hypot(x,y)
    phi=np.arctan2(y,x)
    weights=[(abs(radius-r)<5.5) for r in RINGS]
    phase=np.exp(-1j*np.arange(1,6)[:,None]*phi.ravel())
    basis=[phase[:,mask.ravel()] for mask in weights]
    pos=np.stack((radius-A[0],1+np.mod(phi,2*np.pi)*128/(2*np.pi)))
    kernels={}
    for gas,cov in covariances(axes(INCLINATION_DEG,20) if rot is None else rot).items():
        if gas=="extra": continue
        xy=np.mgrid[-64:65,-64:65].reshape(2,-1)
        kernel=np.exp(-.5*(xy*np.linalg.solve(cov,xy)).sum(0)).reshape(129,129)
        kernels[gas]=kernel/kernel.sum()
    def project(d):
        image=map_coordinates(np.pad(d,((0,0),(1,1)),mode="wrap"),pos,order=1,cval=0.)
        ans={}
        for gas,k in kernels.items():
            blurred=fftconvolve(image,k,mode="same")
            ans[gas]=np.stack([2*(b@blurred[m])/blurred[m].sum() for b,m in zip(basis,weights)])
        return ans
    return project

def run(job):
    law,h,(g,F),fit,w,kind,blocks=job
    field={m:c for m,c in F.items() if kind!="even" or m%2==0}
    profile=smooth(*fit,w)
    project=projector()
    states=[]
    ref=project(np.broadcast_to(profile(A[:,None])[0],(len(A),128)))
    for v,s in evolve(A,128,g,field,h,profile,1.,blocks,True,min_steps=72,reservoir=kind=="reservoir",density_observer=states.append):
        assert np.isfinite(v).all()
    assert len(states)==blocks
    return [ref]+[project(d) for d in states]

def main(base,images,out,extended=False):
    fit=measure(images)
    obs=read(base/"ddo133_parity_1754407/products/density.csv")
    targets={}
    for gas in ("natural","robust"):
        sel=[z for z in obs if z["origin"]=="p3" and int(z["pa"])==20 and z["gas"]==gas]
        assert [(float(z["ring"]),int(z["m"])) for z in sel]==[(a,m) for a in RINGS for m in range(1,6)]
        targets[gas]=np.array([complex(float(z["real"]),float(z["imag"])) for z in sel]).reshape(6,5)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        fields={k:modes(data[f"extended_robust_fine_{k}_plane"]) for k in ("q","g")}
    j=labels.index(("dc14",-.15,-.11))
    jobs=[(law,h[idx,DI],fields[k],fit,w,kind,24 if extended else 12) for law,idx,k in (("q",0,"q"),("d",j,"g"))
          for w in (11.,16.5) for kind in (("reservoir","full") if extended else ("even","full"))]
    with get_context("spawn").Pool(4) as pool:
        hist=pool.map(run,jobs)
    rows=[]; coeff=[]
    for job,series in zip(jobs,hist):
        law,_,_,_,w,kind,_=job
        for gas,z in targets.items():
            for i,state in enumerate(series):
                key=dict(law=law,width=w,kind=kind,gas=gas,myr=i*10)
                y=state[gas]
                assert np.isfinite(y).all()
                if kind=="even" or i==0: assert abs(y[:,::2]).max()<1e-10
                for k,a in enumerate(RINGS):
                    for m,v in enumerate(y[k],1):
                        coeff.append(dict(**key,ring=a,m=m,real=v.real,imag=v.imag))
                for label,idx in (("all",slice(None)),("even",slice(1,None,2)),("odd",slice(None,None,2))):
                    dist=np.linalg.norm((y-z)[:,idx])
                    ref=np.linalg.norm((series[0][gas]-z)[:,idx])
                    rows.append(dict(**key,subset=label,residual=dist,initial=ref,ratio=dist/ref))
    assert len(rows)==(1200 if extended else 624)
    if extended:
        prior=read(base/"ddo133_morphcheck_1754437/products/scores.csv")
        ref=[float(r["residual"]) for r in prior if r["kind"]=="full"]
        assert len(ref)==312
        np.testing.assert_allclose([r["residual"] for r in rows if r["kind"]=="full" and r["myr"]<=120],ref,rtol=0,atol=1e-11)
    out.mkdir()
    write_csv(out/"scores.csv",rows)
    write_csv(out/"coeff.csv",coeff)
    for r in rows:
        if r["kind"]=="even" or r["myr"]!=0: continue
        best=min((z["ratio"],z["myr"]) for z in rows if all(r[k]==z[k] for k in ("law","width","kind","gas","subset")))
        print(r["kind"],r["law"],r["width"],r["gas"],r["subset"],*best)
if __name__=="__main__":
    main(*map(Path,sys.argv[1:4]),extended=sys.argv[4:]==["extended"])
