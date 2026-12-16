"""Propagate hypothetical radial force covariance into the synthetic NGC 4414 fits."""
from functools import lru_cache
import sys
import numpy as np
from scipy.optimize import lsq_linear,minimize_scalar
from hgblur import W,disc,sky,sigma,mass,src,r,bend,rms,save,read
from hgq import rays

pixels = np.load(sys.argv[2])
for name,value in dict(disc=disc,mass=mass,sigma=sigma,sky=sky,rays=rays,r=r).items():
    np.testing.assert_array_equal(pixels[name],value)
prior = read(src/'hgmean_1762507/cases.csv')
radius = np.linalg.norm(disc,axis=1)
keep = np.isin(r,[40,72,104,136])
np.testing.assert_array_equal(r[~keep],[56,88,120])

def features(x):
    return measure(W@x)

def measure(x):
    a = x.reshape(len(r),2,11)
    m = a.mean(axis=(1,2))
    b = bend(a)
    return np.r_[m[keep],b[[0,2]].ravel(),m[~keep],b[1]]

@lru_cache(None)
def halo(model,logrs):
    rs = np.exp(logrs)
    def profile(x):
        if model=='nfw':
            return (np.log1p(x)-x/(1+x))/x**2
        return (x-np.arctan(x))/x**2
    return features(profile(radius/rs)/profile(88/rs))

def fit(y,t,model,whiten,grid):
    target = whiten@y[:26]
    def evaluate(u):
        mat = np.column_stack([t,halo(model,u)])
        a = whiten@mat[:26]
        # Interior plus minima on all three edges of the feasible half strip.
        z = np.linalg.lstsq(a,target,rcond=None)[0]
        if abs(z[0])>.1 or z[1]<0:
            choices = [(v,max(0,a[:,1]@(target-a[:,0]*v)/(a[:,1]@a[:,1]))) for v in (-.1,.1)]
            choices.append((np.clip(a[:,0]@target/(a[:,0]@a[:,0]),-.1,.1),0.))
            z = np.array(min(choices,key=lambda c:np.linalg.norm(target-a@c)))
        d = y-mat@z
        return np.linalg.norm(whiten@d[:26]),d,z,a
    def loss(u):
        return evaluate(u)[0]
    values = np.array([loss(u) for u in grid])
    candidates = [grid[0],grid[-1],grid[values.argmin()]]
    for j in np.where((values[1:-1]<=values[:-2])&(values[1:-1]<=values[2:]))[0]+1:
        sol = minimize_scalar(loss,bounds=(grid[j-1],grid[j+1]),method='bounded',
                              options={'xatol':1e-10})
        assert sol.success
        candidates.append(sol.x)
    u = min(candidates,key=loss)
    score,d,z,a = evaluate(u)
    check = lsq_linear(a,target,bounds=([-.1,0],[.1,np.inf]),tol=1e-13)
    assert check.success
    np.testing.assert_allclose(check.x,z,atol=1e-8)
    np.testing.assert_allclose(score,np.linalg.norm(target-a@z))
    return dict(rs=np.exp(u),edge=int(u in (grid[0],grid[-1])),ml=.6+z[0],amp=z[1],
                score=score,train_mean=rms(d[:4]),train_bend=rms(d[4:26]),
                held_mean=rms(d[26:29]),held_bend=rms(d[29:])),d


from hgblur import beam,points
from scipy.spatial.distance import cdist
D = np.stack([measure(e) for e in np.eye(154)],axis=1)
assert D.shape==(40,154) and np.linalg.matrix_rank(D)==40
np.testing.assert_array_equal(D[:26,~np.repeat(keep,22)],0)
np.testing.assert_array_equal(D[26:,np.repeat(keep,22)],0)
pos = points@sky@beam
gauss = np.exp(-.25*cdist(pos,pos,'sqeuclidean'))
weights = W/np.linalg.norm(W,axis=1)[:,None]
matrices = {'iid':np.eye(154),'sky':gauss,'flux':weights@weights.T}
grid = np.linspace(np.log(5.5),np.log(1408),257)
branches = read(src/'hgbranch_1762539/cases.csv')
rows,checks,bank = [],[],{}
for kind,C in matrices.items():
    for frac in ([0.] if kind=='iid' else [.5,.9,.99]):
        cov = D@((1-frac)*np.eye(154)+frac*C)@D.T
        inv = np.linalg.inv(np.linalg.cholesky(cov))
        train = inv[:26,:26]
        np.testing.assert_allclose(inv@cov@inv.T,np.eye(40),atol=1e-10)
        bank[f'{kind}_{frac}'] = cov
        for h in (4,8):
            for mesh in ('base','wide','fine'):
                a,q,t = -np.sum(pixels[f'{mesh}_{h}'][:,0]*(disc/radius[:,None]),axis=-1)
                y,x = features(q-a),features(t)
                pair = sorted([v for v in branches if v['mesh']==mesh and int(v['h'])==h],key=lambda z:float(z['rs']))
                assert len(pair)==2
                def score(v):
                    d = y-(float(v['ml'])-.6)*x-float(v['amp'])*halo('core',np.log(float(v['rs'])))
                    return np.linalg.norm(train@d[:26])
                checks.append(dict(kind=kind,frac=frac,h=h,mesh=mesh,small=score(pair[0]),large=score(pair[1])))
                for model in ('nfw','core'):
                    row,d = fit(y,x,model,train,grid)
                    trial,_ = fit(y,x,model,train,grid[::2])
                    np.testing.assert_allclose(trial['score'],row['score'],atol=1e-8)
                    cond = np.linalg.norm((inv@d)[26:])
                    np.testing.assert_allclose(np.hypot(cond,row['score']),np.linalg.norm(inv@d))
                    rows.append(dict(kind=kind,frac=frac,h=h,mesh=mesh,model=model,
                                     cond=cond,**row))
assert len(rows)==84
save('cases.csv',rows)
save('ties.csv',checks)
save('summary.csv',[a for a in rows if a['mesh']=='fine'])
np.savez('cov.npz',D=D,**bank)
