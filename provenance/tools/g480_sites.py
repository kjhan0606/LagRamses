"""Measure restart effects in the same parent-defined regions used for IC convergence."""
import json
import sys
from pathlib import Path
import numpy as np

pair = Path(sys.argv[1])
def counts(folder):
    return [v.split() for v in (folder/'run.log').read_text().splitlines() if v.startswith('G480_CENSUS')]
assert len(counts(pair))==20 and counts(pair)==counts(Path('.'))
log = Path('run.log').read_text()
for key in ['FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE','Run completed']:
    assert key in log
with np.load('labels.npz') as f:
    np.testing.assert_array_equal((f['xyz']+[-1,26,-37])%256,np.loadtxt('target.xyz'))
    masks = dict(virial_all=f['virial_votes']==5, inner_any=f['inner_votes']>0,
                 traced=np.ones(2930,dtype=bool))
assert masks['virial_all'].sum()==1170 and masks['inner_any'].sum()==48
key = np.fromfile('G480_SITE_KEYS.bin',dtype='<i4')
assert len(key)==30465513 and key.min()==0
n = 2930*512
np.testing.assert_array_equal(np.sort(key[key>0]),np.arange(1,n+1))

def select(folder):
    result = np.zeros((n,9))
    for rank in range(1,9):
        rows = np.fromfile(folder/f'G480_ID_TRACE_{rank:03}.bin',dtype='<f8').reshape(-1,9)
        assert np.all(np.isfinite(rows))
        ids = rows[:,0].astype(int)
        assert np.array_equal(ids,rows[:,0]) and np.all((ids>=1)&(ids<=len(key)))
        site = key[ids-1]
        if folder==Path('.'):
            assert np.all(site>0)
        idx = site[site>0]-1
        assert len(np.unique(idx))==len(idx) and not result[idx,0].any()
        result[idx] = rows[site>0]
    assert np.all(result[:,1]==11)
    return result

x = select(pair)
np.testing.assert_array_equal(x,select(Path('.')))
y = select(pair/'resume')
np.testing.assert_array_equal(x[:,:2],y[:,:2])
def shape(p):
    s = p.T@p/len(p)
    return s-np.eye(3)*np.trace(s)/3
def centre(a):
    return a-a.mean(axis=0)
norm = np.linalg.norm
out = {}
for name,mask in masks.items():
    a,b = x[mask.repeat(512)],y[mask.repeat(512)]
    assert np.all(np.ptp(a[:,3:6],axis=0)<.5)
    p,u = centre(a[:,3:6]),centre(a[:,6:])
    d = b[:,3:6]-a[:,3:6]
    d -= np.rint(d)
    q,v = p+centre(d),centre(b[:,6:])
    j,k = np.cross(p,u).mean(0),np.cross(q,v).mean(0)
    out[name] = dict(n=len(a),changed=int((a[:,2]!=b[:,2]).sum()),
                     dx_max_cells=float(norm(d,axis=1).max()*2048),
                     internal_velocity=norm(v-u)/norm(u),spin=norm(k-j)/norm(j),
                     shape=norm(shape(q)-shape(p))/norm(shape(p)))
Path('report.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
