"""Check the paired *actual* update of one deliberately diffusive remote face."""
import json
import re
from pathlib import Path
import numpy as np

rows = {}
empty = set()
for rank in range(1, 9):
    # Intel list-directed output wraps long records onto continuation lines.
    text = Path(f'live.{rank:03}').read_text().strip()
    for line in re.split(r'\n[ \t]*(?=[a-z])',text):
        name, *values = line.split()
        n = 2 if name in ('old', 'new', 'minimum') else int(name in ('counts','local','kick','delta','scale'))
        key = (rank,name,*map(int,values[:n]))
        if name=='minimum' and values[n]=='0':
            # Fortran HUGE printed to 16 significant figures exceeds float64.
            assert values[n+1:]==['1.797693134862316E+308']*3, (key,values)
            empty.add(key)
            value = np.array([0.]+[np.finfo(float).max]*3)
        else:
            value = np.array(values[n:],float)
        assert key not in rows and np.isfinite(value).all(), (key,value)
        rows[key] = value

assert empty=={(6,'minimum',lev,stage) for lev in (8,9) for stage in (1,2,3)}, empty
src,dst,*target = map(int,rows[1,'target'])
assert 1 <= src <= 8 and 1 <= dst <= 8 and src != dst
for r in range(1,9):
    assert np.array_equal(rows[r,'target'],rows[1,'target'])
face = rows[src,'face'].astype(int)
d,s = face[3:5]
assert d in (1,2,3) and abs(s)==1
offset = np.eye(3,dtype=int)[d-1]*s
assert np.array_equal(((face[:3]-offset)%16384)//2,target) and np.array_equal(face[5:],target)

eps = np.finfo(float).eps
def check(a,b,*terms):
    scale = abs(a)+abs(b)+sum(abs(t) for t in terms)
    assert np.all(abs(a-b)<=128*eps*scale), (a,b,scale)
    return np.max(abs(a-b))
cross = np.array([rows[r,'cross'] for r in range(1,9)])
assert cross.shape==(8,18)
ghost_err=check(rows[src,'ghost'],cross[src-1])
change = s*(rows[src,'forced']-rows[src,'high'])
assert change.shape==(18,)
errors = {}
for lev,r in ((14,src),(13,dst)):
    old=rows[r,'old',lev,0]
    base=rows[r,'local',lev]
    kick=rows[r,'kick',lev]
    check(kick, rows[src,'finekick' if lev==14 else 'ghostkick'])
    assert np.array_equal(old,rows[r,'old',lev,1])
    pre=old+base+(0 if lev==14 else cross[dst-1])
    actual=rows[r,'new',lev,1]
    expected=old+base+(0 if lev==14 else cross.sum(axis=0))
    errors[lev]=[check(rows[r,'new',lev,0],pre,old,base),
                 check(actual,expected,old,base,*cross),
                 check(rows[r,'old',lev,2],kick+(actual-old),old,actual)]
    effect=change if lev==14 else -change/8
    assert np.any(abs(actual-(expected-effect))>1024*eps*(abs(old)+abs(expected)+abs(base)))
    assert np.array_equal(rows[r,'old',lev,2],rows[r,'new',lev,2])

grids={int(k):v for k,v in json.loads(Path('summary.json').read_text())['initial_grids'].items()}
assert set(grids)==set(range(8,15))
delta=np.zeros(18)
scale=np.zeros(18)
mins=np.full((3,3),np.inf)
counts=np.zeros(5)
peak=0
times=set()
for lev in grids:
    for stage in (1,2,3):
        data=np.stack([rows[r,'minimum',lev,stage] for r in range(1,9)])
        assert data[:,0].sum()==8*grids[lev]-grids.get(lev+1,0)
        mins[stage-1]=np.minimum(mins[stage-1],data[:,1:].min(axis=0))
    for r in range(1,9):
        stats=rows[r,'counts',lev]
        counts+=stats[:5]
        peak=max(peak,stats[5])
        times.add(stats[6])
        delta+=rows[r,'delta',lev]*2.**(-3*lev)
        scale+=rows[r,'scale',lev]*2.**(-3*lev)
ratio=abs(delta)/np.maximum(scale,1e-300)
print(json.dumps(dict(empty_records=sorted(empty),sender=src,owner=dst,face=face.tolist(),ghost_error=ghost_err,
    fine_minus_original=change.tolist(),coarse_minus_original=(-change/8).tolist(),
    errors_before_reverse_after_reverse_after_kick=errors,counts_cf_natural_same_natural_forced=counts.tolist(),
    max_cfl=peak,dt=list(times),source_free_transport=delta.tolist(),relative=ratio.tolist(),
    minimum_predicted_committed_synced=mins.tolist()),indent=2,allow_nan=False),flush=True)
assert len(times)==1 and min(times)>0 and 0<peak<1
assert counts[0]==1039680 and counts[4]==1
assert np.all(mins[:,:2]>0) and np.all(mins[:,2]>=0)
assert ratio.max()<1e-12
