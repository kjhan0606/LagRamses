"""DDO 133 matched final axes at intermediate halo pattern speeds."""
from pathlib import Path
import sys
import numpy as np
from ddo133_static import trajectories, previous, read, write_csv, RINGS, BEAMS


def key(r):
    return int(r["view"]),float(r["width"]),str(r["exchange"]),int(r["myr"])


def main(base,out):
    root=base/"ddo133_static_1754744/products"
    with np.load(root/"endpoints.npz") as data:
        np.testing.assert_array_equal(data["rings"],RINGS)
        np.testing.assert_array_equal(data["beams"],BEAMS)
        endpoints={key(r):z for r,z in zip(read(root/"audit.csv"),data["coeff"])
                   if float(r["omega"])==0}
    assert len(endpoints)==72
    q=previous(base,"ddo133_shellbeam_1754629")
    rot=previous(base,"ddo133_quadrupole_1754656")
    speeds=(2.5,5.,7.5)
    results=trajectories(base,lambda k: speeds+((0.,10.) if k==0 else ()))
    X=np.column_stack((np.ones(6),np.log(RINGS/132)))
    P=np.eye(6)-X@np.linalg.pinv(X)
    fields={}
    replays=0
    for z,r in results:
        k=key(r)
        view,w,ex,age=k
        rk=(view,w,ex=="True","4")
        omega=r["omega"]
        if omega in (0,10):
            replay=endpoints[k] if omega==0 else rot[rk][age//10-1]
            np.testing.assert_allclose(z,replay,atol=1e-10,rtol=0)
            replays+=1
        else:
            assert (k,omega) not in fields
            fields[k,omega]=z
    assert len(fields)==216 and replays==16
    rows=[]
    for k,start in endpoints.items():
        view,w,ex,age=k
        idx=view,w,ex=="True"
        t=age//10-1
        target=q[idx+("q",)][t]
        last=rot[idx+("4",)][t]
        models=np.stack([start]+[fields[k,o] for o in speeds]+[last])
        weights=np.linspace(0,1,5)[:,None,None,None]
        chord=start+weights*(last-start)
        for j,beam in enumerate(BEAMS):
            for m,fn in (("local",lambda x:x@P),("third",lambda x:x[:,1:])):
                def rms(x):
                    return np.linalg.norm(fn(x[:,j]),axis=(1,2))/np.sqrt(6)
                d=rms(models-target)
                e=rms(models-chord)
                assert np.isfinite(d+e).all() and d.min()>0
                best=min(d[0],d[-1])
                rows.append(dict(view=view,width=w,exchange=ex,myr=age,beam=beam,metric=m,
                    stationary=d[0],o25=d[1],o50=d[2],o75=d[3],rotating=d[4],
                    optimum=2.5*d.argmin(),gain=1-d.min()/best,minimum=d.min(),
                    midpoint_error=e[2],max_error=e.max()))
    summary=[]
    for beam in BEAMS:
        for age in (60,120):
            for m in ("local","third"):
                s=[r for r in rows if (r["beam"],r["myr"],r["metric"])==(beam,age,m)]
                assert len(s)==36
                summary.append(dict(beam=beam,myr=age,metric=m,
                    interior=sum(0<r["optimum"]<10 for r in s),
                    max_gain=max(r["gain"] for r in s),
                    **{f:np.median([r[f] for r in s]) for f in
                       ("minimum","gain","midpoint_error","max_error")}))
    out.mkdir()
    write_csv(out/"summary.csv",summary)
    write_csv(out/"cases.csv",rows)
    write_csv(out/"audit.csv",[r for z,r in results])
    np.savez_compressed(out/"endpoints.npz",coeff=np.stack([z for z,r in results]),
                        rings=RINGS,beams=BEAMS)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
