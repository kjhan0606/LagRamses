"""Check centrifugal equilibrium and angular momentum gradients before tracer motion."""
from ddo133_morphgrid import prepare,A,Path,sys,np,write_csv,smooth,KPC,RINGS
from ddo133_tracer import CS,evolve

def main(base,images,out):
    jobs,views=prepare(base,images)
    assert len(jobs)==190
    rows=[]
    r=A*KPC
    for k,rot,fit,obs,(law,ds,dc),halo,(g,F) in jobs:
        profile=smooth(*fit,11.)
        rho,slope=profile(A[:,None])
        gravity=g*r+halo
        v2=gravity-CS**2*slope[:,0]
        assert np.isfinite(v2).all() and np.all(gravity>0)
        # Sign of d(j^2)/dr for the initial axisymmetric state.
        kappa2=np.gradient(r*r*v2,r,edge_order=2)/r**3
        ring=(A>=RINGS.min())&(A<=RINGS.max())
        if v2.min()>0:
            assert list(evolve(A,128,g,F,halo,profile,1.,0,True,min_steps=72))==[]
        rows.append(dict(view=k,law=law,ds=ds,dc=dc,min_v2=v2.min(),at=A[v2.argmin()],
                         min_ring_v2=v2[ring].min(),max_pressure_fraction=(CS**2*slope[:,0]/gravity).max(),
                         min_kappa2=kappa2.min(),negative=int(sum(kappa2<0)),
                         negative_ring=int(sum(kappa2[ring]<0))))
    out.mkdir()
    write_csv(out/"states.csv",rows)
    write_csv(out/"views.csv",views)
    for law in ("qumond","nfw","dc14"):
        block=[r for r in rows if r["law"]==law]
        print(law,len(block),min(r["min_v2"] for r in block),min(r["min_ring_v2"] for r in block),
              max(r["max_pressure_fraction"] for r in block),sum(r["negative"]>0 for r in block),
              sum(r["negative_ring"]>0 for r in block),flush=True)
    assert min(r["min_v2"] for r in rows)>0

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
