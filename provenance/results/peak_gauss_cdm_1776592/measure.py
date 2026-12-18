"""Independent Gaussian-smoothed CDM monopole from particles and two mass grids."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.special import ndtr
from scipy.stats import ncx2

def enclosed(d,r,sigma):
    """Fraction inside radius r for an isotropic Gaussian centred at distance d."""
    u=d/sigma
    v=r/sigma
    z=np.maximum(u,1e-7)
    # The change from u=0 to u=1e-7 is quadratic. Use expm1 at the origin.
    return (ndtr(v-u)-ndtr(-v-u)+
            np.exp(-.5*(v-z)**2)*np.expm1(-2*v*z)/(np.sqrt(2*np.pi)*z))

for r in (1.,2.,4.):
    for sigma in (.8,1.,1.5,2.):
        d=np.array([0.,1e-8,.03,.5,1.,2.,4.,6.,12.,24.])
        np.testing.assert_allclose(enclosed(d,r,sigma),
            ncx2.cdf((r/sigma)**2,3,(d/sigma)**2),atol=2e-14,rtol=2e-13)

mode=sys.argv[1]
target=json.loads(Path('target.json').read_text())
centre=np.array(target['original_xyz'])
if mode=='zoom':
    centre=(centre+target['shift_xyz'])%256
    np.testing.assert_array_equal((centre+.5)/256,target['shifted_box'])
assert target['site']=='l_PP' and mode in ('parent','zoom')
info=dict(tuple(x.strip() for x in line.split('=')) for line in Path('info.txt').read_text().splitlines() if line.count('=')==1)
unit=float(info['unit_l'])/float(info['unit_t'])**2/100
radii=np.loadtxt('reference.tsv')[:,0]
sigmas=np.array([1.,1.5,2.])
assert len(radii)==14 and min(radii)==1 and max(radii)==4
# Truncate at ten Gaussian widths beyond the outer shell and include
# two more cells for donors. All coordinates below use L8 cell units.
n=256
cut=24
shape=(2*cut+1,)*3
maps={key:np.zeros(shape) for key in ('cic','tsc')}
direct=np.zeros((len(sigmas),len(radii)))
total=0.
with h5py.File('data.h5') as f:
    def attr(k):
        return float(np.asarray(f['header'].attrs[k]).item())
    a=attr('aexp')
    om=attr('omega_m')
    np.testing.assert_allclose([a,float(info['aexp'])],.02000715729523397,rtol=1e-10,atol=0)
    p=f['particles']
    count=len(p['mass'])
    assert count==(n**3 if mode=='parent' else 49970817)
    for start in range(0,count,200000):
        sl=slice(start,start+200000)
        m=p['mass'][sl].astype(float)
        assert np.all(p['ptypep'][sl]==0) and m.min()>0
        total+=m.sum()
        xyz=np.column_stack([p[f'x_{k}'][sl] for k in (1,2,3)]).astype(float)
        assert xyz.min()>=0 and xyz.max()<=1
        x=(n*xyz-centre-.5+n/2)%n-n/2
        keep=(abs(x)<=cut+2).all(1)
        if not keep.any():
            continue
        x,m=x[keep],m[keep]
        d=np.linalg.norm(x,axis=1)
        for i,sigma in enumerate(sigmas):
            use=d<=4+10*sigma
            ds,ms=d[use],m[use]
            for j,r in enumerate(radii):
                direct[i,j]+=enclosed(ds,r,sigma)@ms
        for key in maps:
            cic=key=='cic'
            base=np.floor(x+(0 if cic else .5)).astype(int)
            u=x-base
            w=(1-u,u) if cic else (.5*(.5-u)**2,.75-u*u,.5*(.5+u)**2)
            for corner in np.ndindex((len(w),)*3):
                idx=base+corner+cut-(0 if cic else 1)
                valid=((idx>=0)&(idx<=2*cut)).all(1)
                weights=m*w[corner[0]][:,0]*w[corner[1]][:,1]*w[corner[2]][:,2]
                np.add.at(maps[key],tuple(idx[valid].T),weights[valid])
    np.testing.assert_allclose(total,1-attr('omega_b')/om,rtol=2e-6)
factor=1.5*om*a*unit/(4*np.pi*(radii/n)**2)
volume=4*np.pi/3*(radii/n)**3
direct=(direct-volume*total)*factor
d=np.linalg.norm(np.indices(shape)-cut,axis=0).ravel()
out=[]
report={}
for i,sigma in enumerate(sigmas):
    reference=direct[i]
    values=[radii,reference]
    stats={}
    for key,var in [('cic',1/6),('tsc',1/4)]:
        samples=maps[key].ravel()-total/n**3
        for label,width in [('raw',sigma),('matched',np.sqrt(sigma**2-var))]:
            estimate=np.array([enclosed(d,r,width)@samples for r in radii])*factor
            values.append(estimate)
            stats[key+'_'+label]=dict(relative_l2=np.linalg.norm(estimate-reference)/np.linalg.norm(reference),
                peak_abs_ms2=np.max(abs(estimate-reference)))
    report[str(sigma)]=stats
    out.append(np.column_stack([np.full_like(radii,sigma),*values]))
table=np.vstack(out)
assert np.isfinite(table).all()
np.savetxt('profile.tsv',table,delimiter='\t',header='sigma_cells radius_cells direct cic_raw cic_matched tsc_raw tsc_matched')
print(json.dumps(report,indent=2,allow_nan=False))
