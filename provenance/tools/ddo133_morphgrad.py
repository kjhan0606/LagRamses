"""Locate initial angular momentum reversals and test sensitivity to radial smoothing."""
from ddo133_morphgrid import prepare,A,Path,sys,np,write_csv,smooth,KPC,RINGS,read
from ddo133_tracer import CS

def main(base,images,out):
    jobs,_=prepare(base,images)
    ref=read(base/"ddo133_morphinit_1754557/products/states.csv")
    rows=[]; changes=[]
    r=A*KPC
    for job,z in zip(jobs,ref,strict=True):
        k,_,fit,_,(law,ds,dc),halo,(g,F)=job
        assert (k,law,ds,dc)==(int(z["view"]),z["law"],float(z["ds"]),float(z["dc"]))
        for w in (11.,16.5):
            slope=smooth(*fit,w)(A[:,None])[1][:,0]
            grav=g*r+halo
            v2=grav-CS**2*slope
            assert v2.min()>0
            j2=r*r*v2
            grad=np.gradient(j2,r,edge_order=2)/r**3
            cold=np.gradient(r*r*grav,r,edge_order=2)/r**3
            ring=(A>=110)&(A<=165)
            if w==11:
                np.testing.assert_allclose(grad.min(),float(z["min_kappa2"]),atol=1e-9)
                assert sum(grad[ring]<0)==int(z["negative_ring"])
            key=dict(view=k,law=law,ds=ds,dc=dc,width=w)
            for a,b,c in zip(A[ring],grad[ring],cold[ring]):
                if b<0 or c<0: changes.append(dict(**key,arcsec=a,gradient=b,cold=c))
            idx=np.searchsorted(A,RINGS)
            j=np.sqrt(j2[idx])
            rows.append(dict(**key,negative_all=sum(grad<0),negative_ring=sum(grad[ring]<0),
                cold_negative=sum(cold[ring]<0),min_ring=grad[ring].min(),min_cold=cold[ring].min(),
                min_step=np.diff(j).min(),min_cold_step=np.diff(r[idx]*np.sqrt(grav[idx])).min(),
                min_step_at=RINGS[np.diff(j).argmin()],negative_samples=sum(grad[idx]<0)))
    assert len(rows)==380
    for w in (11.,16.5):
        block=[r for r in rows if r["width"]==w]
        print(w,*(sum(r[name]>0 for r in block) for name in ("negative_all","negative_ring","cold_negative","negative_samples")),
              min(r["min_step"] for r in block),min(r["min_cold_step"] for r in block))
    out.mkdir()
    write_csv(out/"checks.csv",rows)
    write_csv(out/"locations.csv",changes)
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
