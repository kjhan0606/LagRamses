"""Test continuous M/L feasibility after allowing a uniform planar frame offset."""
from pathlib import Path
import numpy as np
from n13bounds import optimum,save

src = Path('provenance/results')
angle = np.arange(-5,6)*np.pi/32
unit = np.column_stack((np.cos(angle),np.sin(angle)))
shift = np.array([2.1,-.9])
offset = np.stack([unit@shift,-unit@shift])
test = np.ones((3,2,11))-offset
np.testing.assert_allclose(optimum(test,unit),[0,*shift],atol=1e-8)
test[0,0] += .3
test[0,1] -= .3
assert optimum(test,unit)[0]>.05

from scipy.optimize import linprog
eta = np.tanh(.05*np.log(10)/2)


def solve(g,s,eta=eta,free=True):
    # Minimize absolute excess over the fixed tolerance, in acceleration units.
    def parts(z):
        return (z[:,0]+z[:,1]).ravel()/2,(z[:,0]-z[:,1]).ravel()/2
    m,d = parts(g)
    n,e = parts(s)
    u = np.tile(unit,(len(g),1))*free
    A = np.column_stack([np.vstack((u,-u)),np.r_[e,-e]-eta*np.tile(n,2),-np.ones(2*len(m))])
    b = eta*np.tile(m,2)-np.r_[d,-d]
    fit = linprog([0,0,0,1],A,b,bounds=[(None,None)]*2+[(.5,.7),(None,None)],
                  method='highs',options={'primal_feasibility_tolerance':1e-10,
                                           'dual_feasibility_tolerance':1e-10})
    assert fit.success
    x,y,ml,loss = fit.x
    dual = fit.ineqlin.marginals
    assert dual.max()<=1e-8
    np.testing.assert_allclose(dual@A[:,[0,1,3]],[0,0,1],atol=1e-8)
    slope = -dual@A[:,2]
    lower = dual@b+min(.5*slope,.7*slope)
    np.testing.assert_allclose(lower,loss,atol=1e-8)
    a = m+ml*n
    delta = d+ml*e+u@[x,y]
    np.testing.assert_allclose((abs(delta)-eta*a).max(),loss,atol=1e-8)

    if loss<0 and eta==np.tanh(.05*np.log(10)/2):
        assert np.all(a>abs(delta)) and np.max(abs(np.log10((a+delta)/(a-delta))))<=.05+1e-8
    return loss,ml,x,y


# Only the interior matches when the two radial contrasts reverse sign.
t = np.ones((3,2,11))
v = np.array([1,-1,0])[:,None,None]*np.array([1,-1])[None,:,None]*t
assert solve(t-.6*v,v)[0]<0 and solve(t-.9*v,v)[0]>0

def minimum(g,s,free):
    loss,ml,x,y = solve(g,s,eta,free)
    assert abs(loss)>1e-8
    low,high = 0.,1.
    for _ in range(19):
        mid = .5*(low+high)
        if solve(g,s,mid,free)[0]<0:
            high = mid
        else:
            low = mid
    def dex(a):
        return 2*np.arctanh(a)/np.log(10) if a<1 else np.inf
    assert (low<=eta if loss<0 else high>=eta)
    return dict(loss=loss,ml=ml,x=x,y=y,passed=int(loss<0),lower=dex(low),upper=dex(high))

from lvhis_na import read
base = src/'hgmatch_1762246'
rows,summary = [],[]
with np.load(base/'forces.npz') as f:
    for case in read(base/'cases.csv'):
        name,mode,key,thick,eps,mid,sym = [case[k] for k in ('name','mode','key','thick','eps','mid','sym')]
        g,s = f[f'{name}_{mode}_{key}_{thick}_{eps}']
        if sym=='1':
            s = (s+s[:,::-1])/2
        target = int(mid)+np.array([-32,0,32])
        idx = np.searchsorted(f['r'],target)
        np.testing.assert_array_equal(f['r'][idx],target)
        for free in (0,1):
            d = minimum(g[idx],s[idx],free)
            if not free:
                assert d['passed']==int(case['passed'])
            assert d['passed']>=int(case['passed'])
            rows.append(dict(name=name,mode=mode,key=key,thick=thick,eps=eps,mid=mid,sym=sym,free=free,**d))
assert len(rows)==640
for name in ('NGC2541','NGC4414'):
    for sym in ('0','1'):
        for free in (0,1):
            for eps in ('8','16'):
                group = [a for a in rows if (a['name'],a['sym'],a['free'],a['eps'])==(name,sym,free,eps)]
                summary.append(dict(name=name,sym=sym,free=free,eps=eps,total=len(group),
                                    passed=sum(a['passed'] for a in group),
                                    low=min(a['lower'] for a in group),high=min(a['upper'] for a in group),
                                    mids=' '.join(sorted(set(a['mid'] for a in group if a['passed'])))))
save('summary.csv',summary)
save('cases.csv',rows)
