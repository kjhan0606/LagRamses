"""Bound the LOS error allowed by any common linear angular score."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space

photo,=json.loads(Path('light.json').read_text())
assert photo['galaxy']=='IC1954'
theta=np.arange(-4,5)*np.pi/32
np.testing.assert_allclose(theta,np.deg2rad(json.loads(Path('report.json').read_text())['shared_azimuth_deg']))
harm=np.column_stack([np.ones(9),np.cos(2*theta),np.sin(2*theta)])
basis=np.column_stack([harm,np.tan(theta)[:,None]*harm])
U=null_space(basis.T,rcond=1e-12)
assert U.shape==(9,5)
frozen=json.loads(Path('weights.json').read_text())['weights']

def read(file):
    bank={}
    with open(file) as stream:
        for row in csv.DictReader(stream):
            i,j=int(row['radius_arcsec']),int(row['pair'])
            if i>104 or not 1<=j<=9 or float(row['co_factor'])==0:continue
            assert int(row['covered']) and i in range(40,105,16)
            key=tuple(row[k] for k in ('origin','geometry','mesh','co_factor'))+(row.get('box_kpc','64'),)
            x=bank.setdefault(key,np.full((2,5,9),np.nan))
            idx=(('qumond','newton').index(row['model']),(i-40)//16,j-1)
            assert np.isnan(x[idx])
            x[idx]=(float(row['plus_ms2'])+float(row['minus_ms2']))*5e11
    assert all(np.isfinite(x).all() for x in bank.values())
    return np.stack(list(bank.values()),axis=1)

def axes(pa):
    s,c=np.sin(np.deg2rad(pa)),np.cos(np.deg2rad(pa))
    return np.array([[s,c],[c,-s]])

def covariance(r,g,beam):
    q=g['q']
    p=np.sqrt(1-q*q)*np.cos(theta)
    k=1.e18/(r*np.deg2rad(1/3600)*12800*3.0856775814913673e19)
    pos=np.stack([r*np.cos(theta),q*r*np.sin(theta)],axis=-1).reshape(-1,2)
    sky=np.vstack([pos,-pos])@axes(g['pa_deg'])
    xy=sky@axes(photo['hi']['restoring_beam_pa_deg'])/photo['hi']['restoring_beam_arcsec']
    dist=((xy[:,None,:]-xy[None,:,:])**2).sum(2)
    C=np.exp(-2*np.log(2)*dist) if beam else np.eye(len(sky))
    b=np.diag((k/(2*p**2)).ravel())
    B=np.vstack([b,b])
    u=np.broadcast_to(120*p,(len(r),9)).ravel()
    A=2*B*np.r_[u,-u][:,None]
    return A.T@C@A,2*B.T@(C*C)@B

def bound(X,T,V):
    # Worst variance over geometries is at least any convex average.
    # Omitting the positive quadratic variance further relaxes the bound.
    L=np.linalg.cholesky(T.T@V@T)
    W=np.linalg.solve(L,T.T).T
    np.testing.assert_allclose(W.T@V@W,np.eye(W.shape[1]),atol=1e-7)
    q,n=X@W
    m=len(q)
    A=np.vstack([q,-n])
    G=A@A.T/np.max(np.sum(A*A,axis=1))
    H=np.repeat(np.eye(2),m,axis=1)
    fit=minimize(lambda x:.5*x@G@x,np.full(2*m,1/m),jac=lambda x:G@x,
        bounds=[(0,1)]*(2*m),method='SLSQP',options=dict(ftol=1e-14,maxiter=3000),
        constraints=dict(type='eq',fun=lambda x:H@x-1,jac=lambda x:H))
    assert fit.success,fit.message
    # Any feasible pair bounds the separation, even with an inexact minimum.
    a,b=np.maximum(fit.x,0).reshape(2,m)
    v=(a/a.sum())@q-(b/b.sum())@n
    return np.linalg.norm(v)/3,W@v

def threshold(X,w,covs):
    if np.linalg.norm(w)<1e-12:return 0.
    w=w/np.linalg.norm(w)
    np.testing.assert_allclose(w.reshape(-1,9)@basis,0,atol=1e-8)
    q,n=X@w
    t=max(0.,q.min()-n.max())/3
    def limit(A,B):
        a,b=w@A@w,w@B@w
        assert min(a,b)>0
        return np.sqrt(2*t*t/(a+np.sqrt(a*a+4*b*t*t)))
    return min(limit(*c) for c in covs)

data=read('radial_samples.csv')
assert data.shape==(2,16,5,9)
if Path('fine.csv').exists():
    fine=read('fine.csv')
    assert fine.shape==(2,24,5,9)
    data=np.concatenate([data,fine],axis=1)
out=[]
for ix in ([0,2,4],list(range(5))):
    r=np.arange(40,105,16)[ix,None]
    X=data[:,:,ix,:].reshape(2,data.shape[1],-1)
    T=np.kron(np.eye(len(ix)),U)
    old=np.array(frozen[f'{len(ix)}_linear']).ravel()
    for beam in (False,True):
        covs=[covariance(r,g,beam) for g in photo['geometries'].values()]
        assert len(covs)==2
        trials=[bound(X,T,p*covs[0][0]+(1-p)*covs[1][0]) for p in np.linspace(0,1,11)]
        upper=min(x[0] for x in trials)
        baseline=threshold(X,old,covs)
        lower=max([baseline]+[threshold(X,w,covs) for _,w in trials])
        assert lower<=upper+1e-9
        out.append(dict(rings=len(ix),templates=data.shape[1],beam=beam,frozen=baseline,
                        feasible=lower,upper=upper))
print(json.dumps(out,indent=2,allow_nan=False))
