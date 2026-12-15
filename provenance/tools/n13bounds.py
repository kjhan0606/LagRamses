"""Smallest maximum opposing mismatch under any constant planar frame acceleration."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from lvhis_na import save,read

def optimum(g,unit):
    # g is in physical units. Both sides must remain inward.
    mean = .5*(g[:,0]+g[:,1])
    odd = .5*(g[:,0]-g[:,1])
    if np.any(mean<=0):
        return np.inf,np.nan,np.nan
    # |odd + u dot e| <= eta mean, eta=tanh(log(10) dex/2).
    scale = float(np.median(mean))
    a = np.broadcast_to(unit,(len(g),len(unit),2)).reshape(-1,2)
    b = odd.ravel()/scale
    m = mean.ravel()/scale
    mat = np.column_stack([np.vstack([a,-a]),-np.tile(m,2)])
    rhs = np.r_[-b,b]
    lp = linprog([0.,0.,1.],A_ub=mat,b_ub=rhs,bounds=[(None,None)]*2+[(0,None)],method='highs')
    assert lp.success
    u = lp.x[:2]
    eta = np.max(abs(b+a@u)/m)
    np.testing.assert_allclose(eta,lp.fun,atol=1e-7)
    # Check LP dual feasibility and objective separately.
    dual = lp.ineqlin.marginals
    assert dual.max()<1e-8
    np.testing.assert_allclose(dual@mat[:,:2],0,atol=1e-7)
    assert dual@mat[:,2]<=1+1e-7
    np.testing.assert_allclose(dual@rhs,eta,atol=1e-7)
    dex = 2*np.arctanh(eta)/np.log(10) if eta<1 else np.inf
    return dex,*(u*scale)

def main(run):
    saved = read(run/'screen.csv')
    out = []
    with np.load(run/'fields.npz') as f:
        angles = f['rays'][0]*np.pi/32
        unit = np.column_stack([np.cos(angles),np.sin(angles)])
        radii = f['radius_arcsec']
        trial = np.array([.2,-.07])
        shifts = unit@trial
        g0 = np.broadcast_to([1-shifts,1+shifts],(3,2,11))
        np.testing.assert_allclose(optimum(g0,unit),[0,*trial],atol=1e-8)
        g1 = g0.copy()
        g1[0,0] += .2
        g1[0,1] -= .2
        assert optimum(g1,unit)[0]>.05
        for row in saved:
            if row['frame']!='raw':
                continue
            tag = row['origin']+'_'+row['ml']
            j, = np.flatnonzero(radii==int(row['mid']))
            idx = [j-7,j,j+7]
            g = f[tag+'_raw_g'][idx]
            gr = f[tag+'_relative_g'][idx]
            np.testing.assert_allclose(g.sum(axis=1),gr.sum(axis=1),rtol=1e-12,atol=1e-24)
            best,x,y = optimum(g,unit)
            other = optimum(gr,unit)[0]
            np.testing.assert_allclose(best,other,rtol=1e-6,atol=1e-7)
            if row['max_dex']:
                assert best<=float(row['max_dex'])+1e-6
            out.append(dict(source=tag,mid=radii[j],best_dex=best,ax=x,ay=y,possible=int(best<=.05)))
    assert len(out)==52
    save('bounds.csv',out)
    for tag in sorted({r['source'] for r in out}):
        group = [r for r in out if r['source']==tag]
        print(tag,len(group),sum(r['possible'] for r in group),min(r['best_dex'] for r in group))
    print('joint',sum(all(v['possible'] for v in out if v['mid']==mid) for mid in radii[7:-7]))

if __name__=='__main__':
    main(Path(sys.argv[1]))
