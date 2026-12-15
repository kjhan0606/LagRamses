"""Compare the two complete step-two catalogues without assuming rank or list order."""
from pathlib import Path
import json
import numpy as np
import re

n = 30465513
def read(folder):
    log = (folder/'run.log').read_text()
    ref = (folder/'previous.log').read_text()
    for key in ['FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE','Run completed']:
        assert key in log
    assert not re.search(r'failed to converge|\b(?:nan|infinity|inf)\b|ERROR:',log,re.I)
    def census(text):
        return [v.split() for v in text.splitlines() if v.startswith('G480_CENSUS 2 ')]
    rows = census(log)
    assert rows==census(ref) and len(rows)==10
    assert all(int(v[-1])==0 and int(v[2])==i for i,v in enumerate(rows,8))
    cat = np.zeros((n,8))
    for rank in range(1,9):
        raw = np.fromfile(folder/f'G480_ID_TRACE_{rank:03}.bin',dtype='<f8').reshape(-1,9)
        assert np.isfinite(raw).all()
        ids = raw[:,0].astype(np.int64)-1
        assert np.array_equal(raw[:,0],ids+1) and np.all((ids>=0)&(ids<n))
        assert np.unique(ids).size==ids.size and not np.any(cat[ids,0])
        cat[ids] = raw[:,1:]
    b,l = cat[:,:2].astype(np.int32).T
    assert np.array_equal(b,cat[:,0]) and np.array_equal(l,cat[:,1])
    assert b.min()==8 and b.max()==11 and l.min()==8 and l.max()<=17
    counts = np.bincount((l-8)*5+b-8,minlength=50).reshape(10,5)
    np.testing.assert_array_equal(counts,np.array([v[4:9] for v in rows],dtype=int))
    return cat

a,b = read(Path('.')),read(Path('resume'))
assert np.array_equal(a[:,0],b[:,0])
changed = a[:,1]!=b[:,1]
idx = np.flatnonzero(changed)
report = dict(count=n,level_changed=len(idx),transitions=[],groups=[])
for row,count in zip(*np.unique(np.column_stack((a[idx,:2],b[idx,1])),axis=0,return_counts=True)):
    report['transitions'].append([*map(int,row),int(count)])
dx = b[:,2:5]-a[:,2:5]
dx -= np.rint(dx)
dv = b[:,5:]-a[:,5:]
dist = np.linalg.norm(dx,axis=1)
speed = np.linalg.norm(dv,axis=1)
for name,sel in [('all',slice(None)),('changed',changed),('same',~changed)]+[
        (f'mass{lev}',a[:,0]==lev) for lev in range(8,12)]:
    x,v = dist[sel],speed[sel]
    if not len(x):
        continue
    report['groups'].append(dict(name=name,n=len(x),moved=int(np.count_nonzero(x)),
        velocity_changed=int(np.count_nonzero(v)),max_dx=float(x.max()),max_dv=float(v.max()),
        rms_dx=float(np.sqrt(np.mean(x*x))),rms_dv=float(np.sqrt(np.mean(v*v))),
        rms_dv_ratio=float(np.linalg.norm(v)/np.linalg.norm(a[sel,5:]))))
report['examples']=[[int(i+1),int(a[i,0]),int(a[i,1]),int(b[i,1]),float(dist[i]),float(speed[i])]
                    for i in idx[:100]]
Path('comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
