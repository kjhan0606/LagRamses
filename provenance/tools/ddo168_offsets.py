"""Compare H I bends for matched geometric assumptions and stellar centres."""
from pathlib import Path
import csv
import sys
import numpy as np

out = Path(sys.argv[1])
with (out/'positions.csv').open() as stream:
    labels = [r['label'] for r in csv.DictReader(stream)]
assert labels[:2] == ['moment','rotation']
keys = ['beam','aperture','pa','inc','eps']
groups = {}
with (out/'forces.csv').open() as stream:
    for row in csv.DictReader(stream):
        key = tuple(row[k] for k in keys)
        point = row['centre'],float(row['r'])
        group = groups.setdefault(key,{})
        assert point not in group
        group[point] = row
assert len(groups) == 864
r = np.array([1.24,2.06,2.89])
w = np.array([r[1]-r[2],r[-1]-r[0],r[0]-r[1]])/(r[-1]-r[0])
assert np.allclose([w.sum(), w@r], 0)
records = []
for key, group in groups.items():
    assert len(group)==3*len(labels)
    for mode in ('na_g','robust_g'):
        g = np.array([[float(group[label, radius][mode]) for radius in r] for label in labels])
        assert (g>0).all()
        bend = np.log10(g) @ w
        records.append(dict(zip(keys,key),mode=mode,**dict(zip(labels,bend)),
                            method_change=abs(bend[0]-bend[1]),span=np.ptp(bend),
                            method_flip=int(bend[0]*bend[1]<0),
                            any_flip=int(bend.min()<0<bend.max())))
summary = []
for mode in ('na_g','robust_g'):
    subset = [q for q in records if q['mode']==mode]
    summary.append(dict(mode=mode, n=len(subset),
                        median_method_change=np.median([q['method_change'] for q in subset]),
                        median_span=np.median([q['span'] for q in subset]),
                        max_span=max(q['span'] for q in subset),
                        method_flips=sum(q['method_flip'] for q in subset),
                        any_flips=sum(q['any_flip'] for q in subset)))
for name, rows in [('matched',records),('offsets',summary)]:
    with (out/(name+'.csv')).open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
