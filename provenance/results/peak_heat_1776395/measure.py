"""Resolve the first thermal source by AMR level without subtracting different cosmologies."""
from decimal import Decimal as D
from pathlib import Path
import re
import json

clock = json.loads(Path('clock.json').read_text())
def inventory(log, version):
    width = 33 if version==1 else 35
    parts = re.split(rf'RAR_GLOBAL_INVENTORY_V{version}\s*(before|after)_cooling\s+',log)
    levels = [8] if version==1 else list(range(14,7,-1))
    assert parts[1::2] == ['before','after']*len(levels)
    rows = [[D(x) for x in p.split()[:width]] for p in parts[2::2]]
    energy = 7 if version==1 else 9
    result = {}
    for level,pre,post in zip(levels,rows[::2],rows[1::2]):
        assert len(pre)==len(post)==width and all(x.is_finite() for x in pre+post)
        assert pre[:energy]+pre[energy+1:]==post[:energy]+post[energy+1:]
        assert pre[0]==0 and pre[energy-5]==18 and abs(float(pre[version])-clock['target'])<1e-13
        if version==2:
            assert pre[3]==level
            if level<14:
                assert pre[5:]==last[5:]
        last = post
        a,b = pre[energy],post[energy]
        # Worst-case rounding of the two displayed values alone.
        err = sum(D(10)**v.as_tuple().exponent for v in (a,b))/2
        result[level] = (b-a,err)
    return result,rows[0][energy]

def measure(model):
    folder = Path(model)
    log = (folder/('run.log' if model=='l' else 'rank_0.log')).read_text()
    assert float(log.split('Original cooling varmax =')[1].split()[0])==4
    inv,initial = inventory(log,1 if model=='l' else 2)
    extra = {}
    if model=='l':
        by_level = {}
        count = 0
        for line in log.splitlines():
            if '[RAR_COOLING_LEVEL]' not in line:
                continue
            r = dict(re.findall(r'(\w+)=\s*(\S+)',line))
            level = int(r['level'])
            assert int(r['step'])==0 and level not in by_level
            assert int(r['nonfinite_cells'])==0 and int(r['cooling_rhs_cells'])==0
            assert int(r['heating_rhs_cells'])==int(r['leaf_updates'])
            count += int(r['leaf_updates'])
            by_level[level] = D(r['committed_energy_code'])
        assert sorted(by_level)==list(range(8,15))
        # Only the level 8 call lies inside the V1 inventory bracket.
        left = log.index('RAR_GLOBAL_INVENTORY_V1before_cooling')
        right = log.index('RAR_GLOBAL_INVENTORY_V1after_cooling')
        assert re.findall(r'\[RAR_COOLING_LEVEL\] level=(\d+)',log[left:right]) == ['8']
        net = sum(by_level.values())
        extra = dict(heated_cells=count,inventory_minus_committed=float(inv[8][0]-by_level[8]),
                     relative_mismatch=float((inv[8][0]-by_level[8])/by_level[8]))
        assert abs(extra['relative_mismatch'])<1e-4
    else:
        by_level = {k:v[0] for k,v in inv.items()}
        net = sum(by_level.values())
    return dict(**extra,increment=float(net),relative_to_first_inventory_energy=float(net/initial),
                shares={k:float(v/net) for k,v in by_level.items()},
                increment_by_level={k:float(v) for k,v in by_level.items()},
                inventory_print_bound={k:float(v[1]) for k,v in inv.items()})

result = {m:measure(m) for m in 'lqn'}
q,n = result['q'],result['n']
result['q_minus_n'] = {k:dict(delta=q['increment_by_level'][k]-n['increment_by_level'][k],
                              print_bound=q['inventory_print_bound'][k]+n['inventory_print_bound'][k])
                       for k in range(8,15)}
print(json.dumps(result,indent=2,allow_nan=False))
