"""Test joint frames across all radii and per-angle shifts within triples."""
from pathlib import Path
import numpy as np
from n13bounds import optimum
from lvhis_na import read,save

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



def terms(a):
    m,d = a.mean(axis=1),(a[:,0]-a[:,1])/2
    i,j = np.triu_indices(3,1)
    return m[i]+m[j],d[i]-d[j]

def feasible(g,s,eta):
    m,d = terms(g)
    n,e = terms(s)
    # Include each individual positive mean as a necessary condition.
    c = np.r_[eta*m-d,eta*m+d,g.mean(axis=1)].ravel()
    b = np.r_[eta*n-e,eta*n+e,s.mean(axis=1)].ravel()
    if np.any((b==0)&(c<0)):
        return None
    lo = max(.5,np.max(-c[b>0]/b[b>0],initial=-np.inf))
    hi = min(.7,np.min(-c[b<0]/b[b<0],initial=np.inf))
    if lo>hi:
        return None
    z = g+s*(lo+hi)/2
    mu,delta = z.mean(axis=1),(z[:,0]-z[:,1])/2
    if mu.min()<=0:
        return None
    left = np.max(-eta*mu-delta,axis=0)
    right = np.min(eta*mu-delta,axis=0)
    assert (left-right).max()<1e-10
    return lo,hi

src = Path('provenance/results')
eta = np.tanh(.05*np.log(10)/2)
test = np.ones((3,2,11))
odd = np.array([1.,-1.])[None,:,None]*np.sin(np.arange(11))[None,None,:]
assert feasible(test+odd,test*0,eta)==(.5,.7)
assert feasible(test+np.arange(3)[:,None,None]*odd,test*0,eta) is None
rows,summary,joint = [],[],[]
with np.load(src/'hgmatch_1762246/forces.npz') as f:
    for a in read(src/'hgframe_1762258/cases.csv'):
        if a['free']!='1':
            continue
        tag = '_'.join(a[key] for key in ('name','mode','key','thick','eps'))
        g,s = f[tag]
        mid = int(a['mid'])
        idx = np.searchsorted(f['r'],mid+np.array([-32,0,32]))
        if a['sym']=='1':
            s = s.mean(axis=1,keepdims=True)*np.ones_like(s)
        if mid==72:
            count = 6 if a['name']=='NGC2541' else 7
            loss,ml,x,y = solve(g[:count],s[:count])
            assert abs(loss)>1e-8
            joint.append(dict(tag=tag,name=a['name'],eps=a['eps'],sym=a['sym'],
                              loss=loss,ml=ml,x=x,y=y,passed=int(loss<0)))
        z = feasible(g[idx],s[idx],eta)
        assert z or a['passed']=='0'
        rows.append(dict(tag=tag,name=a['name'],mid=mid,sym=a['sym'],eps=a['eps'],
                         plane=int(a['passed']),angles=int(z is not None),
                         lo=z[0] if z else '',hi=z[1] if z else ''))
assert len(rows)==320
for k in sorted({(a['name'],a['sym'],a['eps']) for a in rows}):
    group = [a for a in rows if (a['name'],a['sym'],a['eps'])==k]
    common = [a for a in joint if (a['name'],a['sym'],a['eps'])==k]
    assert len(common)==16
    summary.append(dict(name=k[0],sym=k[1],eps=k[2],total=len(group),
                        joint=sum(a['passed'] for a in common),plane=sum(a['plane'] for a in group),angles=sum(a['angles'] for a in group)))
save('summary.csv',summary)
save('cases.csv',rows)
save('joint.csv',joint)
