"""Conditional morphology scores at matched DDO 133 geometries and halo assignments."""
import os
from ddo133_morphcheck import projector
from ddo133_parity import (json,SkyCoord,radio,LIGHT,axes,positions,INCLINATION_DEG,CENTER,
                            Path,sys,np,read,grid,TASKS,A,DI,write_csv,get_context,RINGS,smooth,evolve,modes)
from ddo133_viewgrid import VIEWS,KPC


def targets(source,origin,rot,nodes):
    sky,mass=source
    x,y=positions(sky,origin,rot)
    r=np.hypot(x,y)
    phi=np.arctan2(y,x)
    edges=np.r_[nodes-5.5,nodes[-1]+5.5]
    sigma=np.histogram(r,edges,weights=mass)[0]/(np.pi*np.diff((edges*KPC)**2))
    z=[]
    for a in RINGS:
        keep=(r>=a-5.5)&(r<a+5.5)
        m=mass[keep]
        assert m.sum()>0
        z.append([2*(m@np.exp(-1j*k*phi[keep]))/m.sum() for k in range(1,6)])
    return sigma,np.array(z)


def run(job):
    k,rot,fit,obs,(law,ds,dc),halo,(g,F)=job
    key=dict(view=k,law=law,ds=ds,dc=dc)
    project=projector(rot)
    profile=smooth(*fit,11.)
    initial=project(np.broadcast_to(profile(A[:,None])[0],(len(A),128)))
    states=[]
    rows=[]; audit=[]
    for v,s in evolve(A,128,g,F,halo,profile,1.,24,True,min_steps=72,density_observer=states.append):
        assert np.isfinite(v).all()
        audit.append(dict(**key,**s))
        y=project(states.pop())
        for gas,z in obs.items():
            for name,idx in (("all",slice(None)),("even",slice(1,None,2)),("odd",slice(None,None,2))):
                ref=np.linalg.norm((initial[gas]-z)[:,idx])
                gap=np.linalg.norm((y[gas]-z)[:,idx])
                rows.append(dict(**key,gas=gas,subset=name,myr=s["myr"],residual=gap,initial=ref,ratio=gap/ref))
    assert len(audit)==24
    return rows,audit


def prepare(base,images):
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    sources={g:radio(images,g)[:2] for g in ("natural","robust")}
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as z:
        planes,nodes,sigma,stellar=(z[k] for k in ("planes","nodes","sigma","stellar"))
        np.testing.assert_array_equal(z["angles"],VIEWS)
    with np.load(base/"ddo133_mass_1753409_7/products/planes.npz") as z:
        assert str(z["origin"])=="iorio" and z["pa"]==20 and z["ml"]==.3
        np.testing.assert_allclose(stellar,z["extended_mass"],rtol=1e-10)
        alt=np.stack([z[f"extended_robust_fine_{m}_plane"] for m in ("g","q")])
    labels,h=grid(float(stellar),TASKS[5][0],"assigned")
    assert len(labels)==19
    jobs=[]; views=[]
    for k,(di,dp) in enumerate(VIEWS+[(0,0)]):
        center=p3 if k<9 else CENTER
        rot=axes(INCLINATION_DEG+di,20+dp)
        obs={}
        for gas in ("natural","robust"):
            profile,obs[gas]=targets(sources[gas],center,rot,nodes)
        assert np.all(profile>0), (k,profile)
        if k<9:
            np.testing.assert_allclose(profile,sigma[k],rtol=1e-10)
        fields=[modes(plane) for plane in (planes[k] if k<9 else alt)]
        views.append(dict(view=k,origin="p3" if k<9 else "iorio",inclination=INCLINATION_DEG+di,
                          pa=20+dp,dipole=np.linalg.norm(obs["robust"][:,0])))
        for j,label in enumerate(labels):
            jobs.append((k,rot,(nodes,profile),obs,label,h[j,DI],fields[int(j==0)]))
        print("prepared",views[-1],flush=True)
    return jobs,views

def main(base,images,out):
    jobs,views=prepare(base,images)
    out.mkdir()
    rows=[]; audits=[]
    with get_context("spawn").Pool(int(os.environ["SLURM_CPUS_PER_TASK"])) as pool:
        for i,(table,audit) in enumerate(pool.imap(run,jobs,chunksize=1),1):
            rows.extend(table)
            audits.extend(audit)
            if i%19==0: print("tracks",i,flush=True)
    assert len(rows)==27360 and np.isfinite([r["ratio"] for r in rows]).all()
    old=read(base/"ddo133_morphlong_1754458/products/scores.csv")
    ref={(r["law"],r["gas"],r["subset"],int(r["myr"])):float(r["residual"]) for r in old
         if r["kind"]=="full" and float(r["width"])==11 and int(r["myr"])>0}
    assert len(ref)==288
    for r in rows:
        if r["view"]==0 and (r["law"]=="qumond" or (r["law"],r["ds"],r["dc"])==("dc14",-.15,-.11)):
            np.testing.assert_allclose(r["residual"],ref.pop(("q" if r["law"]=="qumond" else "d",r["gas"],r["subset"],r["myr"])),atol=1e-9,rtol=0)
    assert not ref
    best={}
    for r in rows:
        key=tuple(r[k] for k in ("view","gas","subset","law"))
        if key not in best or r["ratio"]<best[key]["ratio"]: best[key]=r
    assert len(best)==180
    for k in range(10):
        for g in sources:
            print(k,g,*[(round(float(b["ratio"]),4),b["myr"],b["ds"],b["dc"]) for b in
                        [best[k,g,"all",name] for name in ("qumond","dc14","nfw")]])
    for name,tab in (("scores",rows),("audit",audits),("views",views),("best",list(best.values()))):
        write_csv(out/(name+".csv"),tab)

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
