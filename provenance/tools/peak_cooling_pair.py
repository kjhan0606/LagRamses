"""Measure the global gas energy increment across the first L14 cooling calls."""
from pathlib import Path
import math
import json
import re
import sys

model, anchor = sys.argv[1:]
assert model in ('l','q')
lcdm = model == 'l'

def measure(root, limit):
    log = (root/('run.log' if lcdm else 'rank_0.log')).read_text()
    assert float(log.split('Original cooling varmax =')[1].split()[0]) == limit
    version, width, offset = (1,33,0) if lcdm else (2,35,2)
    parts = re.split(rf'RAR_GLOBAL_INVENTORY_V{version}\s*(before|after)_cooling\s+',log)
    levels = [None] if lcdm else list(range(14,7,-1))
    assert parts[1::2] == ['before','after']*len(levels)
    rows = [list(map(float,p.split()[:width])) for p in parts[2::2]]
    for i,r in enumerate(rows):
        assert len(r)==width and all(map(math.isfinite,r))
        assert r[0]==0 and r[2+offset]==18 and r[3+offset]>0 and r[7+offset]>0
        assert abs(r[1+offset//2]-.01000222816632185)<1e-13
        if not lcdm:
            assert r[3]==levels[i//2]
        if i%2:
            assert r[:7+offset]+r[8+offset:] == rows[i-1][:7+offset]+rows[i-1][8+offset:]
        elif i:
            assert r[5:]==rows[i-1][5:]
    energy = [r[7+offset] for r in rows]
    delta = energy[-1]-energy[0]
    return dict(before=energy[0],after=energy[-1],mass=rows[0][3+offset],
                increment=delta,relative_increment=delta/energy[0],
                per_call=[b-a for a,b in zip(energy[::2],energy[1::2])])

base = measure(Path(anchor),4)
test = measure(Path('.'),256)
for field in ('before','mass'):
    assert math.isclose(base[field],test[field],rel_tol=1e-12)
diff = test['increment']-base['increment']
print(json.dumps(dict(model=model,baseline=base,tighter=test,
                      shift_over_initial=diff/base['before'],
                      shift_over_increment=diff/base['increment'] if base['increment'] else None),
                 indent=2,allow_nan=False))
