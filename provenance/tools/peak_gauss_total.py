"""Smoothed monopoles at fixed gas, including the full periodic QUMOND source."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import ncx2
from g434_matched_density import snapshot_density
from peak_uniform_force import forces

mode=sys.argv[1]
assert mode in ('parent','zoom')
n=256
target=json.loads(Path('target.json').read_text())
assert target['site']=='l_PP'
centre=np.array(target['original_xyz'])
if mode=='zoom':
    centre=(centre+target['shift_xyz'])%n
    np.testing.assert_array_equal((centre+.5)/n,target['shifted_box'])
info=dict(tuple(x.strip() for x in line.split('=')) for line in Path('info.txt').read_text().splitlines() if line.count('=')==1)
unit=float(info['unit_l'])/float(info['unit_t'])**2/100
delta,meta=snapshot_density(Path('data.h5'))
np.testing.assert_allclose(meta['aexp'],.02000715729523397,rtol=1e-10,atol=0)
rhs=(delta-delta.mean())*(1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code'])
gn,gq,en,eq,extra=forces(rhs,1.2e-10/unit,return_extra=True)
ref=np.loadtxt('reference.tsv')
r,w=ref[:,:2].T
offset=np.indices((9,)*3).reshape(3,-1)-4
d2=(offset**2).sum(0)
for j,radius in enumerate(r):
    off=offset[:,d2==round(radius**2)]
    assert off.shape[1]==w[j]
    if mode=='parent':
        for field,col in [(gn,2),(gq,3)]:
            samples=field[(slice(None),)+tuple((centre[:,None]+off)%n)]
            np.testing.assert_allclose(-(samples*off).sum(0).mean()*unit/radius,
                                       ref[j,col],rtol=1e-10,atol=1e-24)

# Integrate each L8 source as Gaussian masses at cell centres, after the solve.
# Group lattice sites by squared distance for the noncentral chi-square CDF.
off=np.indices((49,)*3).reshape(3,-1)-24
idx=tuple((centre[:,None]+off)%n)
d2=(off**2).sum(0)
mass=np.stack([np.bincount(d2,weights=x[idx]) for x in (rhs,extra)],axis=1)/n**3
data=np.loadtxt('cdm.tsv')
inner=r<=2
def fit(l,q):
    alpha=max(0.,np.average((l*q)[inner],weights=w[inner])/np.average(l[inner]**2,weights=w[inner]))
    err=q-alpha*l
    rms=lambda y: np.linalg.norm(y[~inner]*np.sqrt(w[~inner]))
    return dict(scale=alpha,outer=rms(err)/rms(q),outermost_ms2=err[-1])

report=dict(newton_residual=en,qumond_residual=eq,profiles={})
out=[]
for sigma in (1.,1.5,2.):
    table=data[data[:,0]==sigma]
    np.testing.assert_array_equal(table[:,1],r)
    kernel=ncx2.cdf((r[:,None]/sigma)**2,3,np.arange(len(mass))/sigma**2)
    gas,phantom=(kernel@mass).T*unit/(4*np.pi*(r/n)**2)
    q=gas+phantom
    models=table[:,2:].T+gas
    keys=['direct','cic_raw','cic_matched','tsc_raw','tsc_matched']
    report['profiles'][str(sigma)]={key:fit(l,q) for key,l in zip(keys,models)}
    out.append(np.column_stack([table[:,:2],gas,phantom,q,models.T]))
np.savetxt('total.tsv',np.vstack(out),delimiter='\t',header='sigma radius gas phantom qumond '+' '.join(keys))
print(json.dumps(report,indent=2,allow_nan=False))
