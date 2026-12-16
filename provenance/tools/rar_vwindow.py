"""Volume-averaged restoring forces in finite annuli above NGC 2403.

P and Q remain fixed at the preselected coordinates. A top hat in z
and uniform weight per area give dV proportional to R dR dz. Each
mean Y divided by its central z averages K uniformly in R² and z².
All comparisons have the same azimuth distribution.
"""
from itertools import product
from pathlib import Path
import json
import os

import numpy as np
from scipy.special import roots_legendre
from scipy.sparse import coo_matrix

from rar_isoquad import Sphere, basis, input_disc, points, write
from rar_vscale import read_baseline

TAGS = ("old","0.3","0.4","0.6")
WIDTH = (0.,.25,.50)


def average_operator(S,R,Z,width,order):
    if width==0.:
        x,w = np.zeros(1),np.ones(1)
    else:
        x,w = roots_legendre(order)
        x *= width/2
        w /= 2.
    r,h = np.broadcast_arrays(R+x[:,None],Z+x[None,:])
    weights = (w[:,None]*w[None,:]*r/R).ravel()
    r,h = r.ravel(),h.ravel()
    assert min(r)>0. and min(h)>0.
    np.testing.assert_allclose([sum(weights),weights@h],[1.,Z],atol=2.e-13,rtol=0.)
    s = np.hypot(r,h)
    lp = np.log(s)
    ix = np.searchsorted(S.s,lp)-1
    assert ix.min()>=0 and ix.max()+1<len(S.s)
    a = (lp-S.s[ix])/(S.s[ix+1]-S.s[ix])
    # Combine linear radial interpolation, evaluation of the polar
    # derivative and the averages once for all the disc models.
    ind,loc = np.unique(np.r_[ix,ix+1],return_inverse=True)
    n = len(weights)
    mix = coo_matrix((np.r_[weights*(1.-a),weights*a],
                      (loc,np.tile(np.arange(n),2))),shape=(len(ind),n)).tocsr()
    p,dp = basis(h/s,S.ell[-1])
    c1,c2 = (mix @ (p*(h/s)[:,None])).T, (mix @ (-dp*(r/s)[:,None])).T
    def evaluate(field):
        return np.sum(field[0][:,ind]*c1)+np.sum(field[1][:,ind]*c2)
    return evaluate


def limit(rp,rq,zp,zq,w):
    # Same quantiles of R² and z² in the two weighted apertures.
    assert rp>rq>w/2. and zq>zp>w/2.
    dr = (rp-rq)*(rp+rq-w)
    dz = (zq-zp)*(zq+zp+w)
    qc = np.sqrt(dz/dr)
    # Check each corner directly, including different radial and height ranks.
    vals = []
    for a,b in product((-.5,.5),repeat=2):
        vals.append(((zq+b*w)**2-(zp+b*w)**2)/((rp+a*w)**2-(rq+a*w)**2))
    np.testing.assert_allclose(qc**2,max(vals),atol=1.e-15)
    assert 0.<qc<1.
    return qc


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm compute job with assertions")
    tags,R,z = points()
    baseline = read_baseline(tags,R,z)
    make = input_disc()
    cfg = Path("provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json")
    height = json.loads(cfg.read_text())["stellar_scaleheight_kpc"]
    rows,stats = [], []
    worst = 0.
    for j,l,n in ((3,256,384),(2,512,768)):
        S = Sphere(l,n,1024)
        ops = {}
        for tag,w in product(TAGS,WIDTH):
            i = 2*tags.index(tag)
            for order in ([1] if w==0 else [8,16,32]):
                ops[tag,w,order] = [average_operator(S,R[a],z[a],w,order) for a in (i,i+1)]
        fields = {}
        for fac,h,m in product((1.,.9,1.1,.8,1.2),(.1,.2,.4,.8),(.5,.6,.7)):
            bar = S.newton(make(h,m,fac*height))
            ex = S.excess(bar)
            for (tag,w,order),operators in ops.items():
                i = 2*tags.index(tag)
                b = np.array([op(bar) for op in operators])
                q = b+np.array([op(ex) for op in operators])
                assert np.all(b>0.) and np.all(q>0.) and np.all(np.isfinite(b+q))
                if w==0 and fac==1. and m!=.6:
                    ref = baseline[j,h,m,fac][:,i:i+2]
                    err = np.max(abs(np.stack([b,q])-ref))
                    worst = max(worst,err)
                    assert err<1.e-10
                fields[tag,w,order,fac,h,m] = np.stack([b,q])
                rows.append(dict(setting=j,tag=tag,width=w,order=order,factor=fac,h=h,ml=m,
                                 BP=b[0],BQ=b[1],TP=q[0],TQ=q[1]))
            if (h,m)==(.8,.7):
                print("Solved",j,fac,flush=True)
        for tag,w,order in ops:
            i = 2*tags.index(tag)
            rp,rq = R[i:i+2]
            zp,zq = z[i:i+2]
            qc = limit(rp,rq,zp,zq,w)
            for vary in (False,True):
                params = list(product((1.,.9,1.1,.8,1.2) if vary else (1.,),(.1,.2,.4,.8),(.5,.6,.7)))
                data = np.stack([fields[(tag,w,order)+k] for k in params])
                qp,qq = data[:,1].T
                bn = np.array([x[2]!=.6 for x in params])
                bp,bq = data[bn,0].T
                # Check the Newtonian mass interpolation at all scale heights.
                linear = data[:,0].reshape(-1,3,2)
                np.testing.assert_allclose(linear[:,0]+linear[:,2],2*linear[:,1],rtol=0.,atol=2.e-10)
                yp,yq = qp[:,None]-bp[None,:],qq[:,None]-bq[None,:]
                assert yp.min()>0. and yq.min()>0.
                diff = zq*yp-zp*yq
                relative = diff/(zq*qp[:,None]+zp*qq[:,None])
                a,b = np.unravel_index(np.argmin(relative),relative.shape)
                sk,hk,mk = params[a]
                sl,hl,ml = [v for v in params if v[2]!=.6][b]
                stats.append(dict(setting=j,tag=tag,width=w,order=order,stars=vary,RP=rp,RQ=rq,zP=zp,zQ=zq,
                                  q_sufficient=qc,choices=yp.size,min_YP=yp.min(),min_YQ=yq.min(),
                                  signed=diff.min()/(zp+zq),precision_pct=100*max(0.,relative.min()),
                                  fraction=max(0.,np.min(diff/(zq*yp))),
                                  sq=sk,hq=hk,mq=mk,sb=sl,hb=hl,mb=ml))
                if vary and order in (1,32):
                    print(j,tag,w,*[stats[-1][k] for k in ("q_sufficient","signed","precision_pct","fraction")])
    write("windows",rows)
    write("bounds",stats)
    print("Point recovery, maximum absolute deviation",worst,"rows",len(rows),len(stats))


if __name__=="__main__":
    main()
