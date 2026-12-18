"""Separate the coherent Newtonian field by distance to the source cell."""
import json
from pathlib import Path
import runpy
import numpy as np
from scipy.fft import irfftn,rfftn

s=runpy.run_path(str(Path(__file__).with_name('peak_gauss_shift.py')))
with np.load('previous.npz',allow_pickle=False) as old:
    for k,v in np.load('shift.npz',allow_pickle=False).items():
        np.testing.assert_allclose(v,old[k],rtol=1e-10,atol=1e-24)
n,lap,rhs,ix,bulk,unit,off,xyz,selected,window,gn,values,flux=(s[k] for k in
    ('n','lap','rhs','ix','bulk','unit','off','xyz','selected','window','gn','values','flux_response'))
# A unit cell source with the periodic zero mode projected out.
# The same discrete gradient and Poisson operator as the initial solve apply.
cuts=(8,20)
d2=np.sum(off**2,axis=0)
def decompose(filt,full):
    modes=filt/lap
    modes[0,0,0]=0
    potential=irfftn(modes)
    near={c:np.zeros_like(full) for c in cuts}
    modes=rfftn(rhs)
    for k in range(3):
        green=(np.roll(potential,1,k)-np.roll(potential,-1,k))*n/2
        np.testing.assert_allclose(irfftn(rfftn(green)*modes)[ix],full[:,k],atol=1e-13,rtol=1e-9)
        # Evaluate K(centre-source) for sources at centre+off.
        kernel=green[tuple((-off)%n)]
        for c in cuts:
            mask=d2<=c*c
            weights=kernel[mask]
            assert abs(weights.sum())<1e-12*np.abs(weights).sum()
            positions=off[:,mask]
            for j,i in enumerate(selected):
                near[c][j,k]=rhs[tuple((xyz[i,:,None]+positions)%n)]@weights
        # Check the far contribution directly by zeroing the local support.
        green[tuple(off[:,d2<=400]%n)]=0
        np.testing.assert_allclose(irfftn(rfftn(green)*modes)[ix],full[:,k]-near[20][:,k],
                                   atol=1e-13,rtol=1e-9)
    return near

near=decompose(window,bulk)
raw=gn[(slice(None),)+ix].T
direct=decompose(1.,raw)
fields={'within8':near[8],'beyond8':bulk-near[8],
        'within20':near[20],'beyond20':bulk-near[20],
        'unfiltered_beyond20':raw-direct[20]}
def norm(x):
    return np.linalg.norm(x,axis=1)
out={}
saved=dict(selected=selected,bulk=bulk*unit)
for key,field in fields.items():
    q=np.stack([flux(xyz[i],b)[2] for i,b in zip(selected,field)])
    boost=q/values[:,0]
    assert np.isfinite(boost).all()
    a,b=boost[::2],boost[1::2]
    out[key]=dict(median_norm_over_bulk=float(np.median(norm(field)/norm(bulk))),
                  high=np.median(a,axis=0).tolist(),low=np.median(b,axis=0).tolist(),
                  delta=np.median(a-b,axis=0).tolist(),high_smaller=(a<b).sum(0).tolist(),
                  nonpositive=int((boost<=0).sum()))
    saved[key+'_ms2']=field*unit
    saved[key+'_boost']=boost
np.savez_compressed('origin.npz',**saved)
Path('origin.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
