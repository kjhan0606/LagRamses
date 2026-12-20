"""Verify the fixed level-12 cell independently of all rank-local minima."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from g434_qwork import parse

def thermal(u):
    assert u[0] > 0
    return u[4] - .5*(u[1:4] @ u[1:4])/u[0]

def state(u, a):
    e = thermal(u)
    assert e > 0
    # The same a is used for both states of the split transport operator.
    unit = 2500/a
    return dict(density=u[0], internal=e, T_over_mu_K=(2/3)*e/u[0]*(unit*1e5)**2*1.6735575e-24/1.380649e-16,
                velocity_kms=(unit*u[1:4]/u[0]).tolist())

def main():
    follow = sys.argv[1:]==['follow']
    stop = 288 if follow else 280
    method = 'HLLC1' if follow else 'LLF9'
    stages, cells = {}, {}
    for rank in range(16):
        for line in Path(f'rank_{rank}.log').read_text().splitlines():
            if line.startswith('G434_QWORK_V1'):
                row = parse(line)
                key = (row['step'],row['level'],row['rank'])
                assert key not in stages and row['rank']==rank+1 and not any(row['bad'])
                stages[key] = row
            if not line.startswith('G434_TRACK_V1'):
                continue
            words = line.split()
            step,lev,owner,x,y,z = map(int,words[1:7])
            assert len(words)==18 and step not in cells and owner==rank+1
            assert (lev,x,y,z)==(12,1920,2036,1914)
            values = np.asarray(words[7:],float)
            assert np.isfinite(values).all() and .018 < values[0] < .020
            a = values[0]
            cells[step] = dict(owner=owner,a=a,before=state(values[1:6],a),transported=state(values[6:],a))
    assert sorted(cells)==list(range(276,stop))
    log = Path('rank_0.log').read_text()
    from check import records
    begins = records(log,'RAR_QUMOND_EVOLVE_BEGIN_V1',5)
    ends = records(log,'RAR_QUMOND_EVOLVE_END_V1',5)
    # A normal nstepmax stop logs one last synchronized begin without
    # transporting the gas. It must coincide with the audited endpoint.
    result = json.loads(Path('summary.json').read_text())
    assert 'Run completed' in log and result['final_coarse_step']==stop
    assert result['completed_steps']==stop-276
    np.testing.assert_array_equal(ends[:,0],np.arange(276,stop))
    assert all(276<=i<stop for i,_,_ in stages)
    if len(begins)==len(ends)+1:
        last=begins[-1]
        assert last[0]==stop and last[4]==result['final_leaves']
        np.testing.assert_allclose(last[[1,3]],ends[-1,2],rtol=0,atol=1e-11)
        assert last[2]>0 and last[2]<=.085+1.e-12
        begins=begins[:-1]
    np.testing.assert_array_equal(begins[:,0],ends[:,0])
    np.testing.assert_allclose(begins[:,1:3],ends[:,[1,3]],rtol=0,atol=1e-11)
    np.testing.assert_array_equal(begins[:,4],[result['leaves']]+[r[3] for r in result['regrids'][:-1]])
    for step,_,dt,_,leaves in begins:
        rows = [r for (i,_,_),r in stages.items() if i==step]
        assert sum(r['leaves'] for r in rows)==leaves
        assert all(abs(r['dt']-dt)<1e-12 for r in rows)
        item = cells[int(step)]
        item['minimum_after_transport'] = min(r['internal'][1] for r in rows)
        item['minimum_after_kick'] = min(r['post_min'] for r in rows)
        own = stages[int(step),12,item['owner']]
        assert item['transported']['internal'] >= own['internal'][1]*(1-1e-10)
    with open('response.csv') as f:
        ref, = [r for r in csv.DictReader(f) if r['method']==method and float(r['dt'])==.085]
    first = cells[276]
    np.testing.assert_allclose(first['transported']['internal'],float(ref['target_internal']),rtol=1e-9,atol=0)
    np.testing.assert_allclose(first['transported']['density']/first['before']['density']-1,
                               float(ref['target_density_fraction']),rtol=1e-9,atol=0)
    assert all(cells[i]['a']<cells[i+1]['a'] for i in range(276,stop-1))
    out = dict(method=method,cell=[1920,2036,1914],level=12,history=cells,
               scope='Fixed comoving location. Temperature per mean molecular weight and peculiar velocity at the transport stage only.')
    Path('tracked.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
