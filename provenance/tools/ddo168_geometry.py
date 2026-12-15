"""Paired geometry changes in the DDO 168 H I contrast."""
import csv
import sys
from pathlib import Path
import numpy as np

out = Path(sys.argv[1])
groups = {}
with (out/'forces.csv').open() as stream:
    for row in csv.DictReader(stream):
        key = tuple(row[k] for k in ('beam','aperture','pa','eps'))
        point = (row['centre'],float(row['inc']),float(row['r']))
        block = groups.setdefault(key,{})
        assert point not in block
        block[point] = row
assert len(groups)==24
r = np.array([1.24,2.06,2.89])
w = np.array([r[1]-r[2],r[2]-r[0],r[0]-r[1]])/(r[2]-r[0])
assert np.allclose([w.sum(),w@r],0)
records = []
for key, block in groups.items():
    assert len(block)==18
    for mode in ('na_g','robust_g'):
        def bend(label, inc):
            g = np.array([float(block[label,inc,v][mode]) for v in r])
            assert (g>0).all()
            return np.log10(g)@w
        for label in ('moment','rotation'):
            a,b,c = bend(label,63),bend(label,46.5),bend('hi',46.5)
            records.append(dict(zip(('beam','aperture','pa','eps'),key),mode=mode,centre=label,
                                light63=a,light46=b,hi46=c,tilt=b-a,origin=c-b,both=c-a))
summary = []
for mode in ('na_g','robust_g'):
    for label in ('moment','rotation'):
        rows = [q for q in records if q['mode']==mode and q['centre']==label]
        for k,l in [('light63','light46'),('light46','hi46'),('light63','hi46')]:
            a,b = np.array([[q[k],q[l]] for q in rows]).T
            summary.append(dict(mode=mode,centre=label,start=k,end=l,n=len(a),
                                median_abs=np.median(abs(b-a)),flips=int((a*b<0).sum()),
                                start_median=np.median(a),end_median=np.median(b),
                                end_min=b.min(),end_max=b.max()))
for name, data in [('geometry',records),('effects',summary)]:
    with (out/(name+'.csv')).open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=data[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
