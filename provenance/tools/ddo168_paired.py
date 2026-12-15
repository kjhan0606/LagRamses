"""Matched geometry sensitivity of DDO 168 residuals, with two mesh sizes."""
import csv
import sys
from pathlib import Path
from statistics import median
from itertools import product

base,out = map(Path,sys.argv[1:])
out.mkdir()
keys = 'inc pa map cut tol h support'.split()


def collect(inputs,cells):
    rows = {}
    for path in inputs:
        with (base/path/'products/orientation.csv').open() as f:
            for d in csv.DictReader(f):
                key = tuple(d[k] for k in keys)+(d['model'],)
                assert key not in rows and int(d['cells'])==cells
                rows[key] = d
    assert len(rows)==768
    return rows


def save(name,rows):
    with (out/name).open('x') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


low = collect(['ddo168_orient_1756772'],256)
high = collect([f'ddo168_finepa_1756806_{i}' for i in range(3)],512)
assert low.keys()==high.keys()
axes = [('46.5','57.0','63.0','69.0'),('89.7','95.5','101.3'),('NA','R'),
        ('10','25'),('3','6'),('0.25','0.4'),('valid','zero')]
rows = []
for k in product(*axes):
    record = dict(zip(keys,k))
    for n,data in ((256,low),(512,high)):
        q,b = [data[k+(model,)] for model in ('q','nfw')]
        assert q['nmid']==b['nmid']==low[k+('q',)]['nmid']
        for col in ('pixel','joint','centred','raw'):
            record[f'{col}_{n}'] = float(q[col])-float(b[col])
        for label,d in [('q',q),('nfw',b)]:
            record[f'{label}_gain_{n}'] = float(d['raw'])-float(d['pixel'])
    record['both_gain'] = int(min(record[f'{m}_gain_{n}'] for m in ('q','nfw') for n in (256,512))>0)
    record['mesh_shift'] = abs(record['pixel_512']-record['pixel_256'])
    rows.append(record)
save('paired.csv',rows)
table = []
for inc,pa in product(*axes[:2]):
    sub = [r for r in rows if r['inc']==inc and r['pa']==pa]
    assert len(sub)==32
    vals = [r['pixel_512'] for r in sub]
    table.append(dict(inc=inc,pa=pa,q_lower=sum(v<0 for v in vals),
                      q_lower_na=sum(r['pixel_512']<0 and r['map']=='NA' for r in sub),
                      q_lower_valid=sum(r['pixel_512']<0 and r['support']=='valid' for r in sub),
                      both_gain=sum(r['both_gain'] for r in sub),
                      q_lower_both=sum(r['both_gain'] and r['pixel_512']<0 for r in sub),
                      ranking_flips=sum((r['pixel_512']<0)!=(r['pixel_256']<0) for r in sub),
                      shift_ge_gap=sum(r['mesh_shift']>=abs(r['pixel_512']) for r in sub),
                      max_shift=max(r['mesh_shift'] for r in sub),
                      min_gap=min(vals),median_gap=median(vals),max_gap=max(vals)))
save('summary.csv',table)
for col in keys[:2]+['map','support','h']:
    others = [key for key in keys if key!=col]
    groups = {}
    for r in rows:
        groups.setdefault(tuple(r[k] for k in others),[]).append(r['pixel_512'])
    assert all(len(g)==len(axes[keys.index(col)]) for g in groups.values())
    print(col,'groups',len(groups),'sign_changes',sum(min(g)<0<max(g) for g in groups.values()),
          'median_span',median(max(g)-min(g) for g in groups.values()))
