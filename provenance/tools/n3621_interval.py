"""Exact feasible interval in the amplitude of measured odd W1 structure."""
from pathlib import Path
import numpy as np
from itertools import product
from lvhis_na import save

src = Path('provenance/results')
f = np.load(src/'n3621_odd_1761315/fields.npz')
base = np.load(src/'n3621_relative_1761289/fields.npz')
rays = base['rays']
eta = np.tanh(.05*np.log(10)/2)

def score(g):
    if g.min()<=0:
        return np.inf
    return np.max(abs(np.log10(g[:,0]/g[:,1])))

def interval(e,v):
    # e and v are even and full endpoint projections, including the gas.
    def inequalities(z):
        a,b = z[:,0],z[:,1]
        return np.r_[eta*(a+b)-(a-b),eta*(a+b)+(a-b)]
    assert e.min()>0
    first = inequalities(e)
    slope = inequalities(v)-first
    pos,neg = slope>0,slope<0
    if (first[slope==0]<0).any():
        return None
    lo = max(0.,np.max(-first[pos]/slope[pos],initial=-np.inf))
    hi = min(1.,np.min(-first[neg]/slope[neg],initial=np.inf))
    if lo>hi:
        return None
    mid = (lo+hi)/2
    if (e+mid*(v-e)).min()<=0:
        return None
    assert score(e+mid*(v-e))<=.05+1e-12
    return lo,hi

test = np.ones((3,2,11))
d = np.array([.25,-.25])[None,:,None]
np.testing.assert_allclose(interval(test+d,test-d),[.5-2*eta,.5+2*eta])
assert interval(test+d,test+2*d) is None
assert interval(test,test)==(0.,1.)
out = []
for origin,bins,eps,method,shift,ml in product([0,12,44,80],[16,32],[16,32],['median','clipped'],[-1,0,1],[.5,.7]):
    tag = f'g4_{origin}_{eps}'
    key = f'{tag}_{bins}_{method}_{shift}'
    def projections(model):
        x = f[key+'_'+model+'_0']
        raw = base[tag]+ml*x[2:].reshape(5,3,2,11)
        return raw,raw-rays@(base['centre_'+tag]+ml*x[:2])
    for frame,e,v in zip(['raw','relative'],projections('even'),projections('full'),strict=True):
        for i,mid in enumerate(base['r'][:,1]):
            result = interval(e[i],v[i])
            grid = [score(e[i]+p*(v[i]-e[i]))<=.05 for p in np.linspace(0,1,101)]
            if result is None:
                assert not any(grid)
            else:
                lo,hi = result
                assert all((lo-1e-10<=j/100<=hi+1e-10) for j,b in enumerate(grid) if b)
            out.append(dict(origin=origin,bins=bins,eps=eps,method=method,shift=shift,
                 ml=ml,frame=frame,mid=mid,possible=int(result is not None),
                 low='' if result is None else result[0],high='' if result is None else result[1]))
assert len(out)==1920
save('intervals.csv',out)
summary = []
for frame,bins in product(['raw','relative'],[16,32]):
    group = [x for x in out if x['frame']==frame and x['bins']==bins and x['possible']]
    summary.append(dict(frame=frame,bins=bins,count=len(group),
                        largest=max([x['high'] for x in group],default='')))
save('summary.csv',summary)
