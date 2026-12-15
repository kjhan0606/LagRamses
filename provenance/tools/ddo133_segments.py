"""Closest whitened velocity vectors on piecewise linear inclination paths."""
from pathlib import Path
import sys
import numpy as np
from ddo133_tiltgrid import (load, distances, RESULTS, INCLINATION_DEG, S0, D90, R,
                             COLUMNS, load_curves, read_rows, write_csv)


def along(d, u):
    square = np.sum(u*u,axis=-1)
    return np.clip(np.divide(-np.sum(d*u,axis=-1),square,
                             out=np.zeros_like(square),where=square>0),0.,1.)


def closest(q,h,shared):
    # Paths have shape (nodes, pairs, radii). Keep the whole curve at one angle.
    best = np.full(q.shape[1],np.inf)
    angles = np.zeros((2,len(best)))
    nodes = np.linspace(INCLINATION_DEG-2,INCLINATION_DEG+2,len(q))
    for i,u in enumerate(np.diff(q,axis=0)):
        for j,v in enumerate(-np.diff(h,axis=0)):
            if shared and i!=j:
                continue
            d = q[i]-h[j]
            if shared:
                x = along(d,u+v)
                trials = [(x,x)]
            else:
                a = np.stack((u,v),axis=-1)
                x,y = np.clip((-np.linalg.pinv(a)@d[...,None])[...,0].T,0.,1.)
                trials = [(x,y)]
                for k in (np.zeros_like(x),np.ones_like(x)):
                    trials.extend([(k,along(d+k[:,None]*u,v)),(along(d+k[:,None]*v,u),k)])
            for x,y in trials:
                value = np.linalg.norm(d+x[:,None]*u+y[:,None]*v,axis=1)
                use = value<best
                best[use] = value[use]
                angles[0,use] = nodes[i]+x[use]*(nodes[i+1]-nodes[i])
                angles[1,use] = nodes[j]+y[use]*(nodes[j+1]-nodes[j])
    return best,angles


def checks():
    from scipy.optimize import lsq_linear
    rng = np.random.default_rng(133)
    q,h = rng.normal(size=(2,2,80,6))
    q[1,0] = q[0,0]
    h[1,1] = h[0,1]+q[1,1]-q[0,1]
    q[:,2] = 0
    h[:,2] = 0
    for shared in (True,False):
        d,angles = closest(q,h,shared)
        for i in range(len(d)):
            u,v = q[1,i]-q[0,i],h[0,i]-h[1,i]
            a = (u+v)[:,None] if shared else np.stack((u,v),axis=1)
            fit = lsq_linear(a,h[0,i]-q[0,i],bounds=(0,1),method="bvls")
            np.testing.assert_allclose(d[i],np.linalg.norm(fit.fun),atol=1.e-10,rtol=0.)
            x,y = (angles[:,i]-INCLINATION_DEG+2)/4
            np.testing.assert_allclose(d[i],np.linalg.norm(q[0,i]-h[0,i]+x*u+y*v),atol=1.e-10)


def run(root,job,out):
    checks()
    if job:
        grids = dict(zip(("base","fine"),load(root,job)))
        prior = read_rows(root/"ddo133_tiltgrid_1753775/products/pairs.csv")
    else:
        angles = INCLINATION_DEG+np.array([-2,0,2])
        grids = dict(base=load_curves(root,1753736)*np.sin(np.deg2rad(angles))[:,None,None,None]/S0)
        prior = read_rows(RESULTS/"ddo133_tiltfit_1753755/products/distances.csv")
    errors = read_rows(RESULTS/"ddo133_errors_1753697/products/errors.csv")
    np.testing.assert_array_equal([float(t["radius_arcsec"]) for t in errors],R)
    s = np.array([float(t["err_Vc_kms"]) for t in errors])
    rows,details = [],[]
    for halo,cols in COLUMNS.items():
        for rho in (0.,.5,.9):
            c = np.outer(s,s)*rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
            w = np.linalg.inv(np.linalg.cholesky(c))
            for mesh,v in grids.items():
                for count in sorted({3,len(v)}):
                    a = v[::(len(v)-1)//(count-1)]
                    z = a@w.T
                    h = z[:,:,cols].reshape(count,-1,6)
                    q = np.repeat(z[:,:,0],9,axis=1)
                    previous = np.inf
                    for mode in ("shared","independent"):
                        shared = mode=="shared"
                        discrete = distances(a,cols,w,shared).ravel()
                        ref = np.full(432,np.nan)
                        for t in prior:
                            if (t["halo"],float(t["rho"]),t["mode"])==(halo,rho,mode):
                                ref[9*int(t["source"])+int(t["offset"])] = float(
                                    t[mesh+str(count) if job else "reprojected"])
                        np.testing.assert_allclose(discrete,ref,atol=1.e-10,rtol=0.)
                        d,angles = closest(q,h,shared)
                        assert np.all(d<=np.minimum(discrete,previous)+1.e-10)
                        previous = d
                        key = dict(halo=halo,rho=rho,mesh=mesh,nodes=count,mode=mode)
                        rows.append(dict(**key,grid=sum(discrete>=D90),linear=sum(d>=D90),
                                         max_drop=max(discrete-d),median_drop=np.median(discrete-d),
                                         minimum=d.min()))
                        for i,x in enumerate(d):
                            details.append(dict(**key,source=i//9,offset=i%9,grid=discrete[i],
                                                linear=x,inc_q=angles[0,i],inc_h=angles[1,i]))
    out.mkdir()
    write_csv(out/"summary.csv",rows)
    write_csv(out/"pairs.csv",details)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
