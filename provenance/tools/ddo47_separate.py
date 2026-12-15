"""Separate reduction mismatch from spherical mass constraints and refine halo fits."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from ddo47_bounds import read,write_table,envelope,burkert,M_PER_KPC,G,DARK_FRACTION
from ngc2403_external_halo import halo_parameters,halo_structure,dm_v2

base,out = map(Path,sys.argv[1:])
out.mkdir()
data = [d for i in range(6) for d in read(base/f'ddo47_outer_1756508_{i}/products/rings.csv')]
stars = read(base/'ddo47_outer_1756508_0/products/summary.csv')
rows,profiles = [],[]
for ref in read(base/'ddo47_bounds_1756560/products/summary.csv'):
    key = {k:ref[k] for k in ('inc','cells','ml','window')}
    start = 0 if key['window']=='outer' else 2
    def values(k):
        return np.array([[float(d[k]) for d in data if d['map']==name and all(d[t]==key[t] for t in ('inc','ml','cells'))]
                         for name in ('NA','R')])[:,start:]
    r = values('r')[0]
    q = values('vq')
    b = values('bar')*r*M_PER_KPC/1e6
    sin = np.sin(np.deg2rad(float(key['inc'])))
    floor = {}
    for name,idx in [('NA',[0]),('R',[1]),('joint',[0,1])]:
        for p,label in [(2,'cusp'),(3,'monotone')]:
            err,m,_ = envelope(r,b[idx],q[idx],sin,p)
            floor[name+'_'+label] = err
            if name=='joint':
                np.testing.assert_allclose(err,float(ref[label]),atol=1e-9)
                assert err>=max(floor['NA_'+label],floor['R_'+label])-1e-8
            elif err<1e-8:
                np.testing.assert_allclose(m*1e9,(q[idx[0]]**2-b[idx[0]])*r/G,rtol=1e-8)
    # A single independent nonnegative halo contribution at each radius.
    # At minimum maximum error, the two signed speed residuals cancel.
    target = q.sum(0)
    u = .5*(target+(b[0]-b[1])/target)
    h = u*u-b[0]
    assert min(h)>0
    np.testing.assert_allclose(np.sqrt(b+h).sum(0),target)
    mismatch = np.max(abs(np.sqrt(b+h)-q))*sin
    assert mismatch<=floor['joint_monotone']+1e-8
    m0 = halo_parameters(float(next(t['stars'] for t in stars if t['ml']==key['ml'])),0.,0.)[0]
    def evaluate(dm,rc,detail=False):
        mass = m0*10**dm
        radius,_ = halo_structure(mass,0.)
        v2 = G*DARK_FRACTION*mass/r*burkert(r/rc)/burkert(radius/rc)
        diff = sin*(np.sqrt(b+v2)-q)
        return diff if detail else abs(diff).max()
    def minimum(logrc):
        rc = 10**logrc
        return minimize_scalar(lambda dm:evaluate(dm,rc),bounds=(-.8,1.2),method='bounded',
                               options={'xatol':1e-10})
    grid = np.linspace(-.5,1.5,81)
    i = np.argmin([minimum(t).fun for t in grid])
    best = minimize_scalar(lambda t:minimum(t).fun,bounds=(grid[max(0,i-1)],grid[min(80,i+1)]),
                           method='bounded',options={'xatol':1e-9})
    rc = 10**best.x
    dm = minimum(best.x).x
    delta = evaluate(dm,rc,True)
    peak = abs(delta).max()
    assert floor['joint_monotone']-1e-8<=peak<=float(ref['core_peak'])+1e-6
    rows.append(dict(**key,**floor,mismatch=mismatch,core_peak=peak,core_kpc=rc,
                     mass=m0*10**dm,dm=dm,core_norm=np.linalg.norm(delta,axis=1).max()))
    for j,rad in enumerate(r):
        profiles.append(dict(**key,r=rad,delta_na=delta[0,j],delta_r=delta[1,j],
                             required_na=(q[0,j]**2-b[0,j])*rad/G,required_r=(q[1,j]**2-b[1,j])*rad/G))
assert len(rows)==24
write_table(out/'summary.csv',rows)
write_table(out/'profiles.csv',profiles)
