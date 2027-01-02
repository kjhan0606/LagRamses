"""Check the redshift 39 catalogue using only the archived records."""
import csv
import gzip
from hashlib import sha256
import json
from math import isfinite, isclose
from pathlib import Path

base = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("enable assertions")
for entry in (base/'artifacts.sha256').read_text().splitlines():
    digest, name = entry.split('  ', 1)
    assert sha256((base/name).read_bytes()).hexdigest() == digest
assert (base/'before.txt').read_bytes() == (base/'after.txt').read_bytes()
with (base/'account.psv').open() as f:
    job = next(csv.DictReader(f, delimiter='|'))
assert (job['JobIDRaw'], job['State'], job['ExitCode']) == ('1924435', 'COMPLETED', '0:0')
with gzip.open(base/'peaks.json.gz', 'rt') as f:
    peaks = json.load(f)
report = json.loads((base/'report.json').read_text())
assert report['redshift'] == 39 and report['radii_cells'] == [2, 4]
assert report['common'] == 8226318 <= report['traced'] == 2015*16**3
for key, step in [('l', 1020), ('q', 779)]:
    sample = report['models'][key]
    meta = sample['meta']
    assert meta['step'] == step and meta['model'] == key
    assert isclose(meta['aexp'], .025, rel_tol=1e-12)
    assert meta['active_stars'] == meta['births'] == meta['sinks'] == 0
    assert sample['baseline']['searchable_cells'] >= report['common']
    assert len({tuple(row['xyz']) for row in peaks[key]}) == len(peaks[key])
    for row in peaks[key]:
        assert len(row['rates']) == 2 and all(isfinite(r) for r in row['rates'])
        assert 0 < row['gap'] < row['density']
        assert all(0 <= p < 4096 for p in row['xyz'])
    for mask in ('original', 'common'):
        use = [r for r in peaks[key] if mask == 'original' or r['common']]
        for selection, rows in [('all', use), ('above_mean', [r for r in use if r['density'] > 1]),
                                ('at_or_below_mean', [r for r in use if r['density'] <= 1])]:
            counts = sample[mask][selection]
            assert counts['maxima'] == len(rows)
            for i, radius in enumerate((2, 4)):
                rates = [r['rates'][i] for r in rows]
                assert counts[f'min_rate_r{radius}'] == min(rates, default=None)
                assert counts[f'contracting_r{radius}'] == len([x for x in rates if x < 0])
            for limit, field in [(0, 'contracting_both'), (1, 'slower_than_hubble_both')]:
                assert counts[field] == len([r for r in rows if all(v < limit for v in r['rates'])])
    assert sample['original']['above_mean']['maxima'] == sample['baseline']['strict_maxima']
    common = sample['common']['all']
    print(key, common['maxima'], common['slower_than_hubble_both'], common['contracting_both'])
assert not peaks['q'] and report['models']['q']['common_max_density'] < 1.
