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


def solve(g,s):
    # Minimize absolute excess over the fixed tolerance, in acceleration units.
    def parts(z):
        return (z[:,0]+z[:,1]).ravel()/2,(z[:,0]-z[:,1]).ravel()/2
    m,d = parts(g)
    n,e = parts(s)
    u = np.tile(unit,(len(g),1))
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
    assert abs(loss)>1e-8
    if loss<0:
        assert np.all(a>abs(delta)) and np.max(abs(np.log10((a+delta)/(a-delta))))<=.05+1e-8
    return loss,ml,x,y


# Only the interior matches when the two radial contrasts reverse sign.
t = np.ones((3,2,11))
v = np.array([1,-1,0])[:,None,None]*np.array([1,-1])[None,:,None]*t
assert solve(t-.6*v,v)[0]<0 and solve(t-.9*v,v)[0]>0
rows,summary = [],[]
with np.load(src/'circ_odd_1761639/fields.npz') as f, np.load(src/'lvhis_ring_1761575/rings.npz') as h:
    rr = f['r']
    np.testing.assert_array_equal(rr[:,1],np.arange(392,649,16))
    idx = np.searchsorted(h['r66'][:,1],rr[:,1])
    np.testing.assert_array_equal(h['r66'][idx],rr)
    loc = np.searchsorted(np.unique(rr),rr)
    for bins in (16,32):
        for mode in ('full','outer'):
            passed = []
            group = []
            for eps in (16,32):
                values = f[f's{eps}_{bins}_{mode}']
                for (origin,sky,method),star in zip(f['labels'],values,strict=True):
                    gas = h[f'g66_{eps}_{origin}'][idx]
                    for mid,g,s in zip(rr[:,1],gas,star[loc],strict=True):
                        loss,ml,x,y = solve(g,s)
                        group.append(dict(bins=bins,mode=mode,eps=eps,origin=origin,sky=sky,
                                          method=method,mid=mid,ml=ml,ax=x,ay=y,loss=loss))
            assert len(group)==2176
            rows.extend(group)
            best = min(group,key=lambda v:v['loss'])
            summary.append(dict(**best,passed=sum(v['loss']<0 for v in group)))
save('trials.csv',rows)
save('summary.csv',summary)
