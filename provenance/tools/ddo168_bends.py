"""Matched changes of the three-ring log H I acceleration contrast."""
import csv
import sys
from pathlib import Path
import numpy as np

src, out = map(Path, sys.argv[1:])
out.mkdir()
with src.open() as stream:
    rows = list(csv.DictReader(stream))
fields = ['beam', 'aperture', 'pa', 'inc', 'eps']
groups = {}
for row in rows:
    key = tuple(row[k] for k in fields)
    point = (row['centre'], float(row['r']))
    assert point not in groups.setdefault(key, {})
    groups[key][point] = row
assert len(groups) == 864
r = np.array([1.24, 2.06, 2.89])
w = np.array([r[1]-r[2], r[2]-r[0], r[0]-r[1]])/(r[2]-r[0])
assert np.allclose([w.sum(), w@r], 0)
records = []
for key, block in groups.items():
    assert len(block) == 6
    result = dict(zip(fields, key))
    for centre in ('sparc', 'little'):
        points = [block[centre, radius] for radius in r]
        def col(k):
            return np.array([float(p[k]) for p in points])
        g = np.stack([col('na_g'), col('robust_g')])
        assert (g > 0).all()
        b = np.log10(g)@w
        assert np.isclose(b[1], np.log10(g[0]+col('normalized_delta'))@w)
        result[centre+'_na'], result[centre+'_robust'] = b
        result[centre+'_map_shift'] = b[1]-b[0]
        result[centre+'_max_relative'] = np.max(abs(col('normalized_delta')/g[0]))
    for mode in ('na','robust'):
        result[mode+'_centre_shift'] = result['little_'+mode]-result['sparc_'+mode]
    records.append(result)
summary = []
for field in list(records[0])[len(fields):]:
    a = np.array([p[field] for p in records])
    summary.append(dict(field=field, min=a.min(), median=np.median(a), max=a.max(),
                        median_abs=np.median(abs(a)), positive=int((a>0).sum())))
for left, right in [('sparc_na','sparc_robust'), ('little_na','little_robust'),
                    ('sparc_na','little_na'), ('sparc_robust','little_robust')]:
    print(left, right, sum(p[left]*p[right]<0 for p in records), 'sign changes of', len(records))
for name, data in [('summary',summary), ('bends',records)]:
    with (out/(name+'.csv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
