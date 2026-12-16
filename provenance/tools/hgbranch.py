"""Locate coexisting core minima without tuning to held radii."""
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
    a = (W@x).reshape(len(r),2,11)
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

def fit(y,t,model,w,grid):
    scale = np.r_[np.full(4,.5),np.full(22,np.sqrt(w/22))]
    target = scale*y[:26]
    def evaluate(u):
        mat = np.column_stack([t,halo(model,u)])
        a = mat[:26]*scale[:,None]
        # Interior plus minima on all three edges of the feasible half strip.
        z = np.linalg.lstsq(a,target,rcond=None)[0]
        if abs(z[0])>.1 or z[1]<0:
            choices = [(v,max(0,a[:,1]@(target-a[:,0]*v)/(a[:,1]@a[:,1]))) for v in (-.1,.1)]
            choices.append((np.clip(a[:,0]@target/(a[:,0]@a[:,0]),-.1,.1),0.))
            z = np.array(min(choices,key=lambda c:np.linalg.norm(target-a@c)))
        d = y-mat@z
        return np.linalg.norm(d[:26]*scale),d,z,a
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
    np.testing.assert_allclose(score,np.hypot(rms(d[:4]),np.sqrt(w)*rms(d[4:26])))
    return dict(rs=np.exp(u),edge=int(u in (grid[0],grid[-1])),ml=.6+z[0],amp=z[1],
                score=score,train_mean=rms(d[:4]),train_bend=rms(d[4:26]),
                held_mean=rms(d[26:29]),held_bend=rms(d[29:])),d


from scipy.optimize import brentq
grid = np.linspace(np.log(5.5),np.log(1408),257)
parent = read(src/'hgjoint_1762522/cases.csv')
rows,summary = [],[]
for h in (4,8):
    for mesh in ('base','wide','fine'):
        a,q,t = -np.sum(pixels[f'{mesh}_{h}'][:,0]*(disc/radius[:,None]),axis=-1)
        y,x = features(q-a),features(t)
        @lru_cache(None)
        def branches(w):
            return [fit(y,x,'core',w,g)[0] for g in (grid[grid<=np.log(24)],grid[grid>np.log(24)])]
        def gap(w):
            l,b = branches(w)
            return l['score']**2-b['score']**2
        for w in (0,.01):
            old, = [v for v in parent if int(v['h'])==h and v['mesh']==mesh and v['model']=='core' and float(v['w'])==w]
            np.testing.assert_allclose(min(v['score'] for v in branches(w)),float(old['score']),atol=1e-9)
        if gap(0)*gap(.01)>=0:
            summary.append(dict(h=h,mesh=mesh,cross='',barrier='',small='',large='',ml1='',ml2=''))
            continue
        w = brentq(gap,0,.01,xtol=1e-12)
        pair = branches(w)
        check = fit(y,x,'core',w,grid)[0]
        for v in pair:
            assert v['edge']==0
            np.testing.assert_allclose(v['score'],check['score'],atol=1e-9)
            rows.append(dict(h=h,mesh=mesh,w=w,**v))
        l,b = pair
        mid = np.log(24.)
        probe = fit(y,x,'core',w,np.linspace(mid-1e-6,mid+1e-6,3))[0]
        assert probe['score']>check['score']
        summary.append(dict(h=h,mesh=mesh,cross=w,barrier=probe['score']/check['score'],
                            small=l['rs'],large=b['rs'],ml1=l['ml'],ml2=b['ml']))
save('summary.csv',summary)
save('cases.csv',rows)
