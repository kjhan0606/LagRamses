"""Forward model DDO 133 centroids with a spherical halo fitted to the monopole."""
from pathlib import Path
from multiprocessing import get_context
import sys
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from ddo133_parity import modes
from ddo133_weights import covariances
from ddo133_shellbound import solve
from ddo133_viewgrid import (A,KPC,RINGS,VIEWS,PHI,geometry,axes,INCLINATION_DEG,
                               read,write_csv,smooth,evolve)

BEAMS=("intrinsic","robust","natural")


def transfer(k):
    di,dp=VIEWS[k]
    rot=axes(INCLINATION_DEG+di,20+dp)
    sine=np.sin(np.deg2rad(INCLINATION_DEG+di))
    reference=axes(INCLINATION_DEG,20)
    xy=np.stack([np.cos(PHI),np.sin(PHI)])[:,None]*RINGS[:,None]
    points=(rot@np.linalg.solve(reference,xy.reshape(2,-1))).reshape(xy.shape)
    x,y=np.mgrid[-210:211,-210:211]
    radius=np.hypot(x,y)
    theta=np.arctan2(y,x)
    pos=np.stack((radius-A[0],np.mod(theta,2*np.pi)*128/(2*np.pi)+1))
    def image(z):
        return map_coordinates(np.pad(z,((0,0),(1,1)),mode="wrap"),pos,order=1,cval=0.)
    kernels=[]
    grid=np.mgrid[-80:81,-80:81].reshape(2,-1)
    for name in BEAMS[1:]:
        cov=covariances(rot)[name]
        assert 5*np.sqrt(np.linalg.eigvalsh(cov).max())<80
        kernel=np.exp(-.5*(grid*np.linalg.solve(cov,grid)).sum(0)).reshape(161,161)
        kernels.append(kernel/kernel.sum())
    project=geometry()
    def apply(u,v,d):
        flux=image(d)
        los=sine*(image(u)*np.sin(theta)+image(v)*np.cos(theta))
        fields=np.stack((flux,flux*los))
        results=[project(u,v)[k]]
        for kernel in kernels:
            conv=fftconvolve(fields,kernel[None],mode="same",axes=(1,2))
            weight,num=[map_coordinates(z,points+210,order=1,cval=np.nan) for z in conv]
            assert np.all(weight>0)
            results.append(np.stack([2*((num/weight)*np.exp(-1j*m*PHI)).mean(1) for m in (1,3)]))
        return np.stack(results)
    return apply


def run(job):
    k,law,g,F,h,fit,w,op=job
    project=transfer(k)
    density=[]
    def observe(u,v):
        return project(u,v,density.pop())
    hist=[]
    audit=[]
    for z,s in evolve(A,128,g,F,h,smooth(*fit,w),1.,12,True,min_steps=72,reservoir=op,
                      density_observer=density.append,projector=observe):
        assert not density and np.isfinite(z).all() and s["steps"]==s["myr"]*72//10
        hist.append(z)
        audit.append(dict(view=k,law=law,width=w,exchange=op,**s))
    return (k,law,w,op),np.stack(hist),audit


def main(base,out):
    r=A*KPC
    jobs,checks=[],[]
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"],VIEWS)
        for k,(gp,qp) in enumerate(src["planes"]):
            g,N=modes(gp)
            q,F=modes(qp)
            fit=src["nodes"],src["sigma"][k]
            cases=[("q",q,F,np.zeros_like(r))]
            for tag in ("positive","decreasing"):
                e,v,den=solve(r,g*r,np.sqrt(q*r),tag=="decreasing",crosscheck=True)
                h=v**2-g*r
                assert h.min()>-1.e-8
                checks.append(dict(view=k,law=tag,peak_speed_kms=e,min_density_proxy=den.min()))
                cases.append((tag,g,N,h))
            for law,mono,field,h in cases:
                for w in (11.,16.5):
                    for op in (False,True):
                        jobs.append((k,law,mono,field,h,fit,w,op))
    with get_context("spawn").Pool(8) as pool:
        result=pool.map(run,jobs,chunksize=1)
    curves={key:z for key,z,audit in result}
    assert len(curves)==108
    old=read(base/"ddo133_shellflow_1754603/products/coeff.csv")
    for law in ("q","positive","decreasing"):
        for op in (False,True):
            prior=[r for r in old if r["view"]=="0" and r["law"]==law and r["exchange"]==str(op)]
            ref=np.array([[complex(float(r["c"+m+"r"]),float(r["c"+m+"i"])) for m in ("1","3")] for r in prior])
            np.testing.assert_allclose(curves[0,law,11.,op][:,0].transpose(0,2,1).reshape(-1,2),ref,atol=1.e-10,rtol=0)
    out.mkdir()
    write_csv(out/"audit.csv",[s for key,z,audit in result for s in audit])
    write_csv(out/"profiles.csv",checks)
    np.savez_compressed(out/"centroids.npz",coeff=np.stack(list(curves.values())),rings=RINGS,beams=BEAMS)
    score(curves,out)


def score(curves,out):
    X=np.stack([np.ones(6),np.log(RINGS/132)],axis=1)
    P=np.eye(6)-X@np.linalg.pinv(X)
    rows,summary=[],[]
    for law in ("positive","decreasing"):
        for j,beam in enumerate(BEAMS):
            for tag in ("third","joint","local"):
                for i in range(12):
                    group=[]
                    for k in range(9):
                        for w in (11.,16.5):
                            for op in (False,True):
                                q=curves[k,"q",w,op][i,j]
                                diff=q-curves[k,law,w,op][:,j]
                                if tag=="third":
                                    diff=diff[:,1:]
                                if tag=="local":
                                    diff=diff@P
                                dist=np.linalg.norm(diff,axis=(1,2))
                                group.append(dict(law=law,beam=beam,metric=tag,myr=10*(i+1),
                                    view=k,width=w,exchange=op,matched=dist[i],
                                    free=dist.min(),halo_myr=10*(dist.argmin()+1)))
                    rows.extend(group)
                    summary.append(dict(law=law,beam=beam,metric=tag,myr=10*(i+1),
                        matched_min=min(z["matched"] for z in group),matched_max=max(z["matched"] for z in group),
                        free_min=min(z["free"] for z in group),free_max=max(z["free"] for z in group)))
    assert len(rows)==7776
    write_csv(out/"matches.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
