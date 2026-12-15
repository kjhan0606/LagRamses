"""Verify every compressed position record against the uninterrupted two-step run."""
import json
import re
import sys
from pathlib import Path
import numpy as np

pair = Path(sys.argv[1])
log = Path('run.log').read_text()
for token in ('FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE',
              'IC/namelist omega_b consistent:', 'Run completed'):
    assert token in log
assert not re.search(r'failed to converge|\b(?:nan|infinity|inf)\b|ERROR:',log,re.I)
def census(s):
    return [v.split() for v in s.splitlines() if v.startswith('G480_CENSUS')]
rows = census(log)
assert len(rows)==20 and rows==census((pair/'run.log').read_text())
mg = re.findall(r'Level=\s*(\d+) Step=\s*(\d+) Error=\s*([0-9.E+-]+)',log)
assert set(range(9,12))<=set(int(l) for l,_,_ in mg)
def stops(text):
    return [v.split() for v in text.splitlines() if 'G480_MG_STOP' in v]
events = stops(log)
assert events==stops((pair/'run.log').read_text()) and len(events)==len(mg)
absolute_only = 0
for event,(lev,it,err) in zip(events,mg,strict=True):
    assert event[1:3]==[lev,it] and 0<int(it)<100
    eps,rel,res,initial,rho,floor = map(float,event[3:9])
    assert eps==1e-6 and initial>0 and floor==1e-20*rho**2
    assert rel>=0 and res>=0 and (rel<eps or res<floor)
    assert event[9:]==['T' if rel<eps else 'F','T' if res<floor else 'F','F']
    np.testing.assert_allclose(rel,float(err),rtol=5.1e-4)
    absolute_only += int(rel>=eps)
n = 30465513
seen = np.zeros(n,dtype=bool)
counts = np.zeros((10,5),dtype=np.int64)
for rank in range(1,9):
    old = np.fromfile(pair/f'G480_ID_TRACE_{rank:03}.bin',dtype='<f8').reshape(-1,9)
    new = np.fromfile(f'G480_POSITION_{rank:03}.bin',dtype='<f8').reshape(-1,5)
    assert np.isfinite(new).all()
    ids = new[:,0].astype(int)-1
    assert ids.min()>=0 and ids.max()<n
    assert np.unique(ids).size==len(ids) and not seen[ids].any()
    seen[ids] = True
    i,j = np.argsort(ids),np.argsort(old[:,0])
    np.testing.assert_array_equal(new[i,0],old[j,0])
    np.testing.assert_array_equal(new[i,2:],old[j,3:6])
    tag = new[i,1].astype(int)
    np.testing.assert_array_equal(new[i,1],tag)
    b,l = divmod(tag,100)
    np.testing.assert_array_equal(b,old[j,1])
    np.testing.assert_array_equal(l,old[j,2])
    counts += np.bincount(5*(l-8)+b-8,minlength=50).reshape(10,5)
assert seen.all()
np.testing.assert_array_equal(counts,np.array([v[4:9] for v in rows[-10:]],dtype=int))
Path('report.json').write_text(json.dumps(dict(identical_positions=n,bytes=n*40,
    max_iterations=max(int(i) for _,i,_ in mg),max_residual=max(float(e) for _,_,e in mg),
    absolute_only=absolute_only,solves=len(mg),bins=counts.tolist()),indent=2)+'\n')
