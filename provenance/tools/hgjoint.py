"""Profile NFW and pseudo-isothermal scales with no use of the 88 arcsec triple."""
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

rows,errors,summary = [],{},[]
grid = np.linspace(np.log(5.5),np.log(1408),257)
for h in (4,8):
    for mesh in ('base','wide','fine'):
        a,q,t = -np.sum(pixels[f'{mesh}_{h}'][:,0]*(disc/radius[:,None]),axis=-1)
        y,x = features(q-a),features(t)
        for model in ('nfw','core'):
            old = [o for o in prior if (int(o['height']),o['mesh'],o['model'])==(h,mesh,model)]
            assert len(old)==4
            for case in old:
                d = y-(float(case['ml'])-.6)*x-float(case['amp'])*halo(model,np.log(float(case['rs'])))
                np.testing.assert_allclose([rms(d[:4]),rms(d[26:29]),rms(d[29:])],
                    [float(case[k]) for k in ('train','held','full')],atol=1e-10)
            prev = None
            for w in (0,.01,.1,1,10,100,1000):
                row,d = fit(y,x,model,w,grid)
                trial,_ = fit(y,x,model,w,grid[::2])
                np.testing.assert_allclose(row['score'],trial['score'],atol=1e-8)
                if prev is None:
                    assert row['train_mean']<=min(float(o['train']) for o in old)+1e-10
                else:
                    assert prev['train_mean']<=row['train_mean']+1e-8
                    assert prev['train_bend']>=row['train_bend']-1e-8
                prev = row
                rows.append(dict(h=h,mesh=mesh,model=model,w=w,**row))
                errors[f'{mesh}_{h}_{model}_{w}'] = d
for a in rows:
    if a['mesh']=='fine':
        b,l,f = [errors[f"{k}_{a['h']}_{a['model']}_{a['w']}"] for k in ('base','wide','fine')]
        summary.append(dict(**a,box=rms((l-b)[29:]),spacing=rms((f-b)[29:])))
assert len(rows)==84
save('summary.csv',summary)
save('cases.csv',rows)
np.savez('errors.npz',**errors)
