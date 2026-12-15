"""Minimum frame mismatch for the continuum of gas and star normalizations."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from lvhis_na import save
from n13bounds import optimum

def lower(gas,star,unit,lo,hi):
    # Divide accelerations by gas normalization. Free frame rescales with it.
    scale = np.median(gas+.5*star)
    assert scale>0
    def parts(g):
        m,d = (g[:,0]+g[:,1])/(2*scale),(g[:,0]-g[:,1])/(2*scale)
        return m.ravel(),d.ravel()
    a,b = parts(gas)
    c,d = parts(star)
    assert min((a+c*lo).min(),(a+c*hi).min())>0
    E = np.tile(unit,(len(gas),1))
    def feasible(dex):
        t = np.tanh(dex*np.log(10)/2)
        A = np.column_stack([np.vstack([E,-E]),np.r_[d-t*c,-d-t*c]])
        B = np.r_[t*a-b,t*a+b]
        res = linprog([0.,0.,0.],A_ub=A,b_ub=B,bounds=[(None,None)]*2+[(lo,hi)],
                      method='highs',options={'primal_feasibility_tolerance':1.e-9})
        assert res.status in (0,2),res.message
        if res.success:
            assert (A@res.x-B).max()<2.e-8
            return res.x[-1]
    low,high = 0.,2.
    ml = feasible(high)
    assert ml is not None
    for _ in range(22):
        mid = (low+high)/2
        v = feasible(mid)
        if v is None:
            low = mid
        else:
            high,ml = mid,v
    best = optimum(gas+star*ml,unit)[0]
    assert low-1.e-7<=best<=high+1.e-7
    return low,high,ml

def process(path):
    src = (path/'summary.txt').read_text().splitlines()
    gas_line, = [x for x in src if x.startswith('gas flux signed')]
    measured,published = map(float,gas_line.split()[-2:])
    f = published/measured
    assert 1<f<1.1
    rows = []
    with np.load(path/'fields.npz') as z:
        angle = z['rays'][0]*np.pi/32
        unit = np.column_stack([np.cos(angle),np.sin(angle)])
        r = z['radius_arcsec']
        for key in ('S4G','LVHIS'):
            p,q = [z[f'{key}_{ml}_raw_g'] for ml in (.5,.7)]
            star = (q-p)/.2
            gas = p-.5*star
            np.testing.assert_allclose(gas+.7*star,q,atol=1e-24)
            for j in range(7,len(r)-7):
                idx = [j-7,j,j+7]
                g,s = gas[idx],star[idx]
                lo,hi,ml = lower(g,s,unit,.5/f,.7)
                a,b = [optimum(f*g+m*s,unit)[0] for m in (.5,.7)]
                assert lo<=min(a,b)+1.e-7
                rows.append(dict(origin=key,mid=r[j],factor=f,lower_dex=lo,upper_dex=hi,
                                 ratio=ml,published_05=a,published_07=b))
    save('bounds.csv',rows)
    print(path.name,'gas factor',f,'minimum bracket',min(r['lower_dex'] for r in rows),
          min(r['upper_dex'] for r in rows),'possible',sum(r['lower_dex']<=.05 for r in rows))
    for key in ('published_05','published_07'):
        print(key,min(r[key] for r in rows))

if __name__=='__main__':
    process(Path(sys.argv[1]))
