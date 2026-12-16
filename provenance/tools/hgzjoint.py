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


def solve(g,s,eta=eta):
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

    if loss<0 and eta==np.tanh(.05*np.log(10)/2):
        assert np.all(a>abs(delta)) and np.max(abs(np.log10((a+delta)/(a-delta))))<=.05+1e-8
    return loss,ml,x,y


# Only the interior matches when the two radial contrasts reverse sign.
t = np.ones((3,2,11))
v = np.array([1,-1,0])[:,None,None]*np.array([1,-1])[None,:,None]*t
assert solve(t-.6*v,v)[0]<0 and solve(t-.9*v,v)[0]>0

from lvhis_na import read
from itertools import product

def common(g,s):
    def terms(a):
        return np.concatenate([a,10**.05*a-a[:,::-1]]).ravel()
    b,d = terms(g),terms(s)
    if np.any((d==0)&(b<0)):
        return None
    lo = max(.5,np.max(-b[d>0]/d[d>0],initial=-np.inf))
    hi = min(.7,np.min(-b[d<0]/d[d<0],initial=np.inf))
    if lo>hi:
        return None
    a = g+.5*(lo+hi)*s
    if a.min()<=0:
        return None
    assert np.max(abs(np.log10(a[:,0]/a[:,1])))<=.050000001
    return lo,hi

base = src/'hgz_1762299'
rows,summary = [],[]
with np.load(base/'forces.npz') as f:
    for case in read(base/'cases.csv'):
        tag,step,ref = case['tag'],case['step'],case['ref']
        g,s = f[step+'_'+tag]
        for mid in (72,88,104,0):
            idx = np.searchsorted(f['r'],mid+np.array([-32,0,32])) if mid else np.arange(7)
            a,b = g[idx],s[idx]
            pair = common(a,b)
            if not mid:
                assert int(pair is not None)==int(case['passed'])
            row = dict(tag=tag,ref=ref,step=step,height=case['height'],mid=mid,
                       passed=int(pair is not None),lo=pair[0] if pair else '',hi=pair[1] if pair else '')
            if ref=='isolated':
                loss,ml,x,y = solve(a,b)
                assert abs(loss)>1e-8 and (not pair or loss<0)
                row.update(free=int(loss<0),loss=loss,ml=ml,x=x,y=y)
            else:
                row.update(free='',loss='',ml='',x='',y='')
            rows.append(row)
assert len(rows)==1280
for ref,mid in product(('isolated','32','16','8','point'),(72,88,104,0)):
    group = [a for a in rows if a['ref']==ref and a['mid']==mid]
    assert len(group)==64
    passed = [a for a in group if a['passed']]
    lo = max(a['lo'] for a in passed) if len(passed)==64 else 1
    hi = min(a['hi'] for a in passed) if len(passed)==64 else 0
    summary.append(dict(ref=ref,mid=mid,total=len(group),passed=len(passed),
                        lo=lo if lo<=hi else '',hi=hi if lo<=hi else '',
                        free=sum(a['free'] for a in group) if ref=='isolated' else ''))
save('cases.csv',rows)
save('summary.csv',summary)
