"""Intersect feasible M/L intervals on identical sky wedges across two force grids."""
from pathlib import Path
import sys
from collections import defaultdict
from vla_angst_metadata import read_csv,write_csv

def overlap(rows,tags):
    if any(r[t]!='1' for t in tags for r in rows):
        return None
    lo = max(float(r[t+'_lo']) for t in tags for r in rows)
    hi = min(float(r[t+'_hi']) for t in tags for r in rows)
    return (lo,hi) if .5<=lo<=hi<=.7 else None

assert __debug__
groups = defaultdict(dict)
names = []
for folder,dx in zip(sys.argv[1:],(4,2),strict=True):
    path = Path(folder)
    tab = read_csv(path/'summary.csv')
    if dx==4:
        names = [r['name'] for r in tab]
        sources = read_csv(path/'sources.csv')
    assert names==[r['name'] for r in tab] and len(names)==10
    assert sources==read_csv(path/'sources.csv')
    for a in read_csv(path/'details.csv'):
        key = tuple(a[k] for k in ('name','bins','phase','pa','joint','projection'))
        trial = (dx,a['iso'],a['t'],a['eps'])
        assert trial not in groups[key]
        groups[key][trial] = a

out = []
for key,table in sorted(groups.items()):
    assert len(table)==32
    row = dict(zip(('name','bins','phase','pa','joint','projection'),key))
    tests = [('raw',['raw']),('central',['central']),('both',['raw','central'])]
    for tag,cols in tests:
        values = []
        for dx,iso,t,eps in table:
            if dx==4:
                values.append(overlap([table[j,iso,t,eps] for j in (4,2)],cols))
        full = overlap(table.values(),cols)
        row[tag+'_count'] = sum(v is not None for v in values)
        row[tag+'_lo'],row[tag+'_hi'] = full if full else ('','')
    out.append(row)
summary = []
for name in names:
    for cut in (.5,.75):
        subset = [a for a in out if a['name']==name and float(a['joint'])>=cut]
        stats = dict(name=name,cut=cut,pairs=len(subset))
        for tag,cols in tests:
            stats[tag+'_any'] = sum(a[tag+'_count']>0 for a in subset)
            stats[tag+'_all'] = sum(a[tag+'_lo']!='' for a in subset)
        summary.append(stats)
write_csv(Path('ranges.csv'),out)
write_csv(Path('summary.csv'),summary)
