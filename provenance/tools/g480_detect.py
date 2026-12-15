"""Masked, covariance-weighted separation of individual velocity templates."""
from pathlib import Path
from statistics import NormalDist
import sys
import numpy as np
from scipy.spatial.distance import cdist
from scipy.linalg import null_space,block_diag
from scipy.optimize import minimize
from g480_shot import W,write

def mask(z,cut):
    mass = z['mass']
    valid = z['valid'].copy()
    med = np.array([np.median(row[v]) for row,v in zip(mass,valid)])
    valid &= mass>=med[:,None]*cut
    ids = z['idx'].ravel()
    # One row per supported antipodal triplet. Merge repeated pixels.
    rows,keys = [],[]
    for j,w in enumerate(W):
        for t in range(32):
            a = np.zeros((6,64))
            a[:,[t,t+32]] = w[:,None]
            if valid[a!=0].all():
                rows.append(a.ravel())
                keys.append((j,t))
    A = np.array(rows)
    used = np.any(A!=0,axis=0)
    uniq,first,inv = np.unique(ids[used],return_index=True,return_inverse=True)
    pos = z['p'].reshape(-1,2)[used][first]
    D = A[:,used]@np.eye(len(uniq))[inv]
    v = z['values'][...,0,:,:].reshape(2,2,3,2,2,6,384)
    obs = v[...,used][...,first]@D.T
    np.testing.assert_allclose(obs,v@A.T,atol=1e-10)
    np.testing.assert_allclose(D.sum(1),0.,atol=1e-12)
    j,t = np.array(keys).T
    angle = t*np.pi/32
    basis = np.stack([np.ones(len(t)),np.cos(2*angle),np.sin(2*angle),np.cos(4*angle),np.sin(4*angle)],1)
    low = np.hstack([basis*(j==k)[:,None] for k in (0,1)])
    # Exact angular leakage from independent first and third velocity modes on
    # each nominal ring, sampled at the actual pixel position angles.
    u = np.arctan2(z['p'][...,1],z['p'][...,0])
    terms = [np.stack([np.cos(a),np.sin(a),np.cos(3*a),np.sin(3*a)],1) for a in u]
    leak = A@block_diag(*terms)
    x = np.linalg.solve(np.linalg.cholesky(z['cov']),pos.T).T
    beam = np.exp(-cdist(x,x,'sqeuclidean')/4)
    print('mask',cut,'positive',valid.sum(1),'rays',np.bincount(j,minlength=2),'pixels',len(pos))
    return obs,D,beam,low,leak

def separate(q,h):
    # Primal convex mixtures give an upper bound. Their unit difference gives
    # a lower bound from the extreme projections, with a common threshold.
    n,m = len(q),len(h)
    Z = np.vstack((q,-h))
    scale = np.linalg.norm(Z,axis=1).max()
    B = Z@Z.T/scale**2
    eq = block_diag(np.ones((1,n)),np.ones((1,m)))
    x0 = np.r_[np.ones(n)/n,np.ones(m)/m]
    fit = minimize(lambda x:.5*x@B@x,x0,jac=lambda x:B@x,method='SLSQP',
                   bounds=[(0.,1.)]*(n+m),constraints=dict(type='eq',fun=lambda x:eq@x-1,jac=lambda x:eq),
                   options=dict(ftol=1.e-14,maxiter=2000))
    assert fit.success,fit.message
    x = np.maximum(fit.x,0)
    x[:n] /= x[:n].sum()
    x[n:] /= x[n:].sum()
    diff = x@Z
    upper = np.linalg.norm(diff)
    direction = diff/max(upper,1e-14)
    qmin,hmax = (q@direction).min(),(h@direction).max()
    lower = max(0.,qmin-hmax)
    assert -1e-10<=upper-lower<2e-4,(lower,upper)
    return lower,upper,direction,.5*(qmin+hmax)

def main(parent):
    rows = []
    normal = NormalDist().inv_cdf(.95)
    with np.load(parent/'models.npz') as z:
        for cut in (0.,.5):
            v,D,beam,low,leak = mask(z,cut)
            for white in (.1,1.):
                C = D@(white*np.eye(len(beam))+(1-white)*beam)@D.T
                for mode,X in [('nominal',low),('leakage',np.hstack([low,leak]))]:
                    N = null_space(X.T,rcond=1.e-10)
                    if N.shape[1]==0:
                        print('no residual dimension',cut,mode)
                        continue
                    T = np.linalg.solve(np.linalg.cholesky(N.T@C@N),N.T)
                    np.testing.assert_allclose(T@C@T.T,np.eye(len(T)),atol=1e-9)
                    np.testing.assert_allclose(T@X,0,atol=1e-9)
                    y = v@T.T
                    for high in (0,1):
                        for age in (10,20,30,40,50,60,0):
                            def points(law,da):
                                a = y[:,da,:,law,high]
                                if age:
                                    a = a[:,:,age//10-1]
                                return a.reshape(-1,len(T))
                            q,h = [points(law,1) for law in (0,1)]
                            u,vv = [points(law,0) for law in (0,1)]
                            l,b,vec,mid = separate(q,h)
                            held = min((u@vec).min()-mid,mid-(vv@vec).max())
                            both,upper,_,_ = separate(np.vstack((q,u)),np.vstack((h,vv)))
                            rows.append(dict(cut=cut,white=white,mode=mode,dimension=len(T),high=high,age=age,
                                fine_lower=l,fine_upper=b,coarse_signed_margin=held,
                                both_lower=both,both_upper=upper,fine_sigma=l/(2*normal),
                                frozen_sigma=max(0.,min(held,l/2))/normal,both_sigma=both/(2*normal)))
                            if white==.1 and (age in (0,30,60) or (cut==0 and mode=='nominal' and high)):
                                print(cut,mode,len(T),high,age,*[round(x,6) for x in (l,held,both,rows[-1]['both_sigma'])],flush=True)
    write(Path('limits.csv'),rows)

if __name__=='__main__':
    main(Path(sys.argv[1]))
