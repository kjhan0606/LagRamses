"""Measure the global gas energy increment across the first L14 cooling calls."""
from pathlib import Path
import math
import json
import re
import sys

model, anchor = sys.argv[1:]
assert model in ('l','q','n')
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
    calls = [b-a for a,b in zip(energy[::2],energy[1::2])]
    if lcdm:
        # Finer levels finish before the sole V1 bracket at levelmin.
        left = log.index('RAR_GLOBAL_INVENTORY_V1before_cooling')
        right = log.index('RAR_GLOBAL_INVENTORY_V1after_cooling')
        assert re.findall(r'\[RAR_COOLING_LEVEL\] level=(\d+)',log[left:right]) == ['8']
        calls = []
        for line in log.splitlines():
            if '[RAR_COOLING_LEVEL]' in line:
                fields = dict(re.findall(r'(\w+)=\s*(\S+)',line))
                assert int(fields['step'])==int(fields['nonfinite_cells'])==0
                assert int(fields['level'])==14-len(calls)
                calls.append(float(fields['committed_energy_code']))
        assert len(calls)==7 and all(map(math.isfinite,calls))
        assert math.isclose(calls[-1],energy[-1]-energy[0],rel_tol=1e-4)
    delta = math.fsum(calls)
    return dict(first_inventory_energy=energy[0],last_inventory_energy=energy[-1],mass=rows[0][3+offset],
                increment=delta,relative_to_first_inventory=delta/energy[0],
                levels_14_to_8=calls)

base = measure(Path(anchor),4)
test = measure(Path('.'),256)
for field in (('mass',) if lcdm else ('first_inventory_energy','mass')):
    assert math.isclose(base[field],test[field],rel_tol=1e-12)
diff = test['increment']-base['increment']
print(json.dumps(dict(model=model,baseline=base,tighter=test,
                      shift_over_first_inventory=diff/base['first_inventory_energy'],
                      shift_over_increment=diff/base['increment'] if base['increment'] else None),
                 indent=2,allow_nan=False))
