"""DDO 133 matched endpoint comparison for a non-tumbling halo."""
from multiprocessing import get_context
from pathlib import Path
import sys
import numpy as np
from ddo133_tracer import evolve,MYR
from ddo133_shellbeam import transfer,smooth
from ddo133_quadrupole import A,KPC,VIEWS,solve,modes,read,write_csv,BEAMS,RINGS,basis,fit


def run(job):
    k,w,op,age,omega,g,N,h,profile,delta=job
    end=age*MYR
    phi=np.arange(128)*2*np.pi/128
    wave=delta[...,None]*np.exp(2j*phi)
    def extra(t):
        # phi_inertial = phi + 10*(t-end), in kpc and km/s units.
        return (wave*np.exp(2j*(10-omega)*(t-end))).real
    np.testing.assert_allclose(extra(end),wave.real)
    if omega==0:
        dt=2*np.pi/128/10
        np.testing.assert_allclose(extra(end-dt),np.roll(wave.real,1,axis=-1),atol=1e-11)
    density=[]
    project=transfer(k)
    def observe(u,v):
        d=density.pop()
        return project(u,v,d) if steps[0]==age//10 else None
    steps=[1]
    for z,s in evolve(A,128,g,N,h,smooth(*profile,w),1.,age//10,True,min_steps=72,
                      reservoir=op,density_observer=density.append,projector=observe,extra_force=extra):
        assert not density and s["steps"]==s["myr"]*72//10
        steps[0]+=1
    assert np.isfinite(z).all() and s["myr"]==age
    return z,dict(view=k,width=w,exchange=op,omega=omega,**s)


def previous(base,name):
    root=base/name/"products"
    audit=read(root/"audit.csv")
    result={}
    with np.load(root/"centroids.npz") as src:
        np.testing.assert_array_equal(src["rings"],RINGS)
        np.testing.assert_array_equal(src["beams"],BEAMS)
        for i,z in enumerate(src["coeff"]):
            t=audit[12*i]
            key=int(t["view"]),float(t["width"]),t["exchange"]=="True",t["law"]
            assert key not in result
            result[key]=z
    return result


def trajectories(base, speeds):
    jobs=[]
    r=A*KPC
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"],VIEWS)
        for k,(gp,qp) in enumerate(src["planes"]):
            g,N=modes(gp)
            q,F=modes(qp)
            e,v,den=solve(r,g*r,np.sqrt(q*r),False)
            assert e==0 and min(den)>0
            B=basis(r,den,4)
            delta=B@fit(B,F[2]-N[2])
            for w in (11.,16.5):
                for op in (False,True):
                    for age in (60,120):
                        for omega in speeds(k):
                            jobs.append((k,w,op,age,omega,g,N,v*v-r*g,(src["nodes"],src["sigma"][k]),delta))
    with get_context("spawn").Pool(8) as pool:
        return pool.map(run,jobs,chunksize=1)


def main(base,out):
    old=previous(base,"ddo133_shellbeam_1754629")
    old.update(previous(base,"ddo133_quadrupole_1754656"))
    result=trajectories(base, lambda k: (0,10) if k==0 else (0,))
    X=np.stack([np.ones(6),np.log(RINGS/132)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    rows=[]
    for z,s in result:
        key=s["view"],s["width"],s["exchange"]
        age=s["myr"]
        t=age//10-1
        q,h,c=[old[key+(law,)][t] for law in ("q","positive","4")]
        if s["omega"]==10:
            np.testing.assert_allclose(c,z,atol=1e-10,rtol=0)
            continue
        for j,beam in enumerate(BEAMS):
            for name,fn in (("joint",lambda x:x),("local",lambda x:x@P),("third",lambda x:x[1:])):
                a,b,d=[np.linalg.norm(fn(q[j]-v[j])) for v in (h,c,z)]
                rows.append(dict(beam=beam,metric=name,myr=age,view=key[0],width=key[1],
                                 exchange=key[2],sphere=a,rotating=b,stationary=d))
    summary=[]
    for beam in BEAMS:
        for metric in ("joint","local","third"):
            for age in (60,120):
                group=[r for r in rows if (r["beam"],r["metric"],r["myr"])==(beam,metric,age)]
                assert len(group)==36
                a,b,d=[np.array([r[key] for r in group]) for key in ("sphere","rotating","stationary")]
                summary.append(dict(beam=beam,metric=metric,myr=age,stationary_min=min(d),
                    stationary_max=max(d),below_sphere=sum(d<a),below_rotating=sum(d<b),
                    static_sphere=np.median(d/a),rotating_sphere=np.median(b/a),static_rotating=np.median(d/b)))
    out.mkdir()
    write_csv(out/"summary.csv",summary)
    write_csv(out/"matches.csv",rows)
    write_csv(out/"audit.csv",[s for z,s in result])
    np.savez_compressed(out/"endpoints.npz",coeff=np.stack([z for z,s in result]),rings=RINGS,beams=BEAMS)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
