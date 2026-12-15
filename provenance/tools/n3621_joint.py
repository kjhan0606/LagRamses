"""Joint feasibility in W1 mass-to-light ratio and odd light at fixed gas field."""
from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import linprog
from lvhis_na import save


def solve(g,e,d):
    # Variables are m and q=m*p. The original domain becomes a trapezoid.
    x = np.stack((g,e,d),axis=-1).reshape(3,2,11,3)
    x /= np.max(abs(x))
    total = (x[:,0]+x[:,1]).reshape(-1,3)
    diff = (x[:,0]-x[:,1]).reshape(-1,3)
    def project(m,q):
        return x @ [1,m,q]
    def score(m,q):
        a = project(m,q)
        return np.max(abs(np.log10(a[:,0]/a[:,1]))) if a.min()>0 else np.inf
    # Positive opposing sums plus finite ratio bounds guarantee strict positivity.
    for m,p in product([.5,.7],[0,1]):
        assert (total @ [1,m,m*p]).min()>1e-8
    def feasible(t):
        eta = np.tanh(t*np.log(10)/2)
        h = np.vstack((diff-eta*total,-diff-eta*total,[0,-1,1]))
        r = linprog([0,0],A_ub=h[:,1:],b_ub=-h[:,0],bounds=[(.5,.7),(0,.7)],
                    method='highs',options={'primal_feasibility_tolerance':1e-10,
                                             'dual_feasibility_tolerance':1e-10})
        assert r.status in (0,2),r.message
        if r.success:
            m,q = r.x
            assert .5-1e-9<=m<=.7+1e-9 and -1e-9<=q<=m+1e-9
            assert score(m,q)<=t+1e-7
            return m,q
    ok = feasible(.05) is not None
    lo,hi = 0.,score(.7,0)
    assert np.isfinite(hi)
    best = (.7,0.)
    while hi-lo>1e-6:
        mid = (lo+hi)/2
        point = feasible(mid)
        if point is None:
            lo = mid
        else:
            hi,best = mid,point
    m,q = best
    achieved = score(m,q)
    assert lo-1e-7<=achieved<=hi+1e-7
    assert (lo<=.05 if ok else hi>=.05)
    return dict(passed=int(ok),lower=lo,upper=hi,witness=achieved,ml=m,odd=q/m)


def test():
    a = np.ones((3,2,11))
    b = np.array([1,-1])[None,:,None]*a
    d = b.copy()
    d[1] *= -1
    # The first two rings force m=.6 and q=.3 at zero mismatch.
    z = solve(2*a-.6*b-.3*d,b,d)
    np.testing.assert_allclose([z['ml'],z['odd']],[.6,.5],atol=1e-5)
    assert z['passed'] and z['upper']<1e-6
    z = solve(2*a+.3*b,a,0*a)
    assert not z['passed']
    np.testing.assert_allclose(z['witness'],np.log10(3/2.4),atol=1e-6)


def main():
    src = Path('provenance/results')
    f = np.load(src/'n3621_odd_1761315/fields.npz')
    base = np.load(src/'n3621_relative_1761289/fields.npz')
    rows = []
    for origin,bins,eps,method,shift in product([0,12,44,80],[16,32],[16,32],['median','clipped'],[-1,0,1]):
        tag = f'g4_{origin}_{eps}'
        key = f'{tag}_{bins}_{method}_{shift}'
        rays = base['rays']
        def star(model):
            v = f[key+'_'+model+'_0']
            return v[2:].reshape(5,3,2,11)-rays@v[:2]
        g = base[tag]-rays@base['centre_'+tag]
        e = star('even')
        d = star('full')-e
        for i,r in enumerate(base['r'][:,1]):
            rows.append(dict(origin=origin,bins=bins,eps=eps,method=method,shift=shift,
                             mid=r,**solve(g[i],e[i],d[i])))
    assert len(rows)==480
    save('joint.csv',rows)
    summary = []
    for bins,r in product([16,32],base['r'][:,1]):
        group = [a for a in rows if a['bins']==bins and a['mid']==r]
        assert len(group)==48
        summary.append(dict(bins=bins,mid=r,count=len(group),passed=sum(a['passed'] for a in group),
                            best_lower=min(a['lower'] for a in group),best_upper=min(a['upper'] for a in group)))
    save('summary.csv',summary)


if __name__=='__main__':
    test()
    main()
