"""Verify the G451 z39 measurements and derived manuscript quantities."""
from pathlib import Path
from hashlib import sha256
from statistics import median
import json
import gzip
from math import isclose

if not __debug__:
    raise RuntimeError('assertions required')
root = Path(__file__).resolve().parent
for folder in (root, root/'deformation'):
    for row in (folder/'artifacts.sha256').read_text().splitlines():
        digest, name = row.split('  ', 1)
        assert sha256((folder/name).read_bytes()).hexdigest() == digest
assert (root/'before.txt').read_text() == (root/'after.txt').read_text()
d = json.loads((root/'flow.json').read_text())
anchor = json.loads((root/'aperture.json').read_text())
for name in ('all_sites','at_peaks','units','radii_cells','epoch'):
    assert d[name] == anchor[name]
assert d['epoch'] == 39 and d['radii_cells'] == [2,4]
n = 8226318
assert d['rms']['all_sites']['l_slower_q_faster_both'] == 4447434
print(f'Fraction expanding more slowly in LCDM at both radii = {4447434/n:.5%}')
with gzip.open(root/'matched.json.gz', 'rt') as f:
    peaks = json.load(f)
assert len(peaks['l']) == 1864 and not peaks['q']
deformation = json.loads((root/'deformation/rates.json').read_text())['z39']
assert deformation['centres'] == 6729464
for model in 'lq':
    a = d['rms']['all_sites'][model]
    u = d['units'][model]
    assert min(a['minimum']) > 0 and a['centres'] == n
    assert a['contracting'] == [0,0] and d['comparison'][model]['changed_contraction'] == [0,0]
    assert isclose(u['aexp'], .025, rel_tol=1.e-12)
    assert d['checks'][model]['max_abs_difference'] < 2.e-15
    if model == 'l':
        assert a['slower_than_H_both'] == 4447434
    else:
        assert a['faster_than_H_both'] == n and min(a['minimum']) > 1
    b = d['rms']['at_peaks']['l'][model]
    v = [p['rms_'+model] for p in peaks['l']]
    assert b['centres'] == len(v)
    assert b['slower_than_H_both'] == sum(max(pair)<1 for pair in v)
    assert b['faster_than_H_both'] == sum(min(pair)>1 for pair in v)
    for radius, column in enumerate(zip(*v)):
        for field, reduction in (('minimum',min), ('maximum',max), ('median',median)):
            assert isclose(b[field][radius], reduction(column),rel_tol=1.e-14)
    for point in peaks['l']:
        for grid,com in zip(point[model], point['rms_'+model]):
            assert (grid-1)*(com-1) >= 0 and abs(com-1)+1.e-13 >= abs(grid-1)
    cell = u['box_kpc']/4096
    print(model, 'sphere radii in proper kpc', [r*cell for r in d['radii_cells']])
    # The stencil analysis used the nominal box length. Switching to its
    # larger spacing moves rates towards H and preserves the aperture signs.
    alt = deformation['models'][model]['dx']
    assert isclose(cell,deformation['models'][model]['old_dx'], rel_tol=1.e-12) and alt > cell
    for offset in ('1','2','4'):
        entry = deformation['scales'][offset][model]
        expected = 38 if (model,offset)==('l','1') else 0
        assert entry['counts'] == [deformation['centres']-expected, expected, 0, 0]
        assert entry['one_or_more_contracting'] == expected
        assert entry['min_trace'] > 0 and entry['volume_contracting'] == 0
        assert (entry['min_rates'][0] < 0) == (expected>0)
        print(model, offset, expected, entry['min_rates'][0], entry['min_trace'])
