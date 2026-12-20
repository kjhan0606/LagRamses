"""Intersect the same level-12 cells in a pair of Group 434 cosmologies."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

root = Path(sys.argv[1])
data, keys, counts = [], [], []
control = len(sys.argv) == 3 and sys.argv[2] == '--newton'
first = ('newton195', 'newton', 'gas') if control else (62, 'lcdm', 'lcdm')
row = 'Newtonian_baryons' if control else 'LCDM'
for step, file, model in [first, (195, 'early', 'qumond_endpoint')]:
    data.append(np.load(root/f'data{step}.npy', mmap_mode='r'))
    keys.append(np.load(root/f'keys{step}.npy'))
    with open(f'census_{step}.csv') as f:
        entry = next(r for r in csv.DictReader(f) if r['level']=='12' and r['min_axes']=='3')
    counts.append(int(entry['complete']))
    assert len(data[-1]) == len(keys[-1]) and np.all(np.diff(keys[-1])>0)
    assert data[-1]['valid'].sum() == counts[-1]
    epoch = json.loads(Path(file+'.json').read_text())[model]['aexp']
    np.testing.assert_allclose(epoch, .015019007540725183, rtol=1e-12, atol=0)

# Align integer parent keys in chunks. Within each parent the two runs
# use the same child convention. Keep only equal-volume complete stencils.
tab = np.zeros((4, 4), dtype=np.int64)
sign = np.zeros((2, 2), dtype=np.int64)
totals = np.zeros((2, 6))
for start in range(0, len(keys[0]), 65536):
    sl = slice(start, start+65536)
    a = keys[0][sl]
    idx = np.minimum(np.searchsorted(keys[1], a), len(keys[1])-1)
    common = (a == keys[1][idx])[:, None]
    u, v = data[0][sl], data[1][idx]
    keep = common & u['valid'] & v['valid']
    if not keep.any():
        continue
    u, v = u[keep], v[keep]
    tab += np.bincount(4*u['axes']+v['axes'], minlength=16).reshape(4, 4)
    sign += np.bincount(2*(u['div']>0)+(v['div']>0), minlength=4).reshape(2, 2)
    for j, p in enumerate((u, v)):
        assert np.isfinite(p['div']).all() and np.all(p['div'][p['axes']==3] > 0)
        totals[j] += [len(p), p['rho'].sum(), p['rho'][p['div']>0].sum(),
                      p['rho'][p['axes']==3].sum(), p['score'].sum(), p['div'].sum()]
n = int(tab.sum())
assert n == sign.sum() and 0 < n <= min(counts)
out = dict(complete=counts, common=n, rows=row, columns='QUMOND',
           axes=tab.tolist(), divergence_nonpositive_positive=sign.tolist())
for model, (size, mass, out_mass, axial_mass, score, div) in zip((row,'QUMOND'), totals):
    assert size == n
    out[model] = dict(positive_divergence_mass_fraction=out_mass/mass,
                      three_expanding_axes_mass_fraction=axial_mass/mass,
                      mean_score=score/n, mean_div_times_dx=div/n)
Path('comparison.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
# Remove only the four unarchived temporary arrays created in this job.
assert root.parent == Path('/tmp') and root.name.startswith('g434_meshpair_')
for step in (first[0], 195):
    for name in ('data', 'keys'):
        (root/f'{name}{step}.npy').unlink()
root.rmdir()
