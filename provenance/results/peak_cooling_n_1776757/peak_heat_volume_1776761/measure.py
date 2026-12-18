"""Compare the thermal increment per volume in the L14 pilot at a common epoch."""
from decimal import Decimal as D
import json
import re
from pathlib import Path
import sys

def read(name):
    return json.loads(Path(name).read_text(),parse_float=D)

def measure(root, model, limit):
    lcdm = model=='l'
    log = (root/('run.log' if lcdm else 'rank_0.log')).read_text()
    assert D(log.split('Original cooling varmax =')[1].split()[0]) == limit
    info = read(root/'summary.json')
    # The LCDM mesh changes after cooling and before the main-step report.
    mesh = log.split("[RAR_COOLING_LEVEL]" if lcdm else "RAR_GLOBAL_INVENTORY_V2before_cooling",1)[0]
    grids = {int(k):int(v) for k,v in re.findall(r'Level\s+(\d+) has\s+(\d+) grids',mesh)}
    assert max(grids)==14
    leaves = {k:8*grids[k]-grids.get(k+1,0) for k in range(8,15)}
    assert min(leaves.values())>0
    assert sum(v*8**(14-k) for k,v in leaves.items())==8**14
    times = read('times.json')[model]
    if lcdm:
        assert info['final_a']==times['scale_factor']
        values = {}
        for line in log.splitlines():
            if '[RAR_COOLING_LEVEL]' not in line:
                continue
            fields = dict(re.findall(r'(\w+)=\s*(\S+)',line))
            level = int(fields['level'])
            assert level not in values and int(fields['leaf_updates'])==leaves[level]
            assert int(fields['step'])==int(fields['nonfinite_cells'])==0
            values[level] = [D(fields['committed_energy_code'])]
    else:
        assert info['final_scale_factor']==times['scale_factor']
        assert not info['regrids'] and info['leaves']==info['final_leaves']==sum(leaves.values())
        chunks = re.split(r'RAR_GLOBAL_INVENTORY_V2\s*(before|after)_cooling\s+',log)
        assert chunks[1::2]==['before','after']*7
        values = {}
        for k,x,y in zip(range(14,7,-1),chunks[2::4],chunks[4::4]):
            a,b = [[D(v) for v in s.split()[:35]] for s in (x,y)]
            assert a[3]==b[3]==k and a[0]==b[0]==0
            assert a[:9]+a[10:]==b[:9]+b[10:]
            values[k] = [b[9],-a[9]]
    assert set(leaves)==set(values)
    delta = {k:sum(v) for k,v in values.items()}
    error = {k:sum(D(10)**v.as_tuple().exponent for v in vs)/2 for k,vs in values.items()}
    net = sum(delta.values())
    # Normalize by the box mean gas density. This is not the mass of gas on each level.
    unit = (D(10000)/times['scale_factor'])**2/times['gas_fraction_code']/times['physical_years_table']
    rows = {}
    for k,count in leaves.items():
        volume = D(count)/D(8)**k
        rows[k] = dict(leaves=count, volume=volume, heat=delta[k], print_error=error[k],
                       relative_to_box_mean=delta[k]/volume/net,
                       rate_per_mean_density_kms2_yr=unit*delta[k]/volume)
    return rows

def compare(a,b):
    assert a['leaves']==b['leaves']
    diff = b['heat']-a['heat']
    bound = a['print_error']+b['print_error']
    return dict(delta=diff, print_bound=bound, exceeds_print_bound=abs(diff)>bound,
                relative_shift=diff/a['heat'])

mode = sys.argv[1]
if mode=='base':
    result = {m:measure(Path(m),m,4) for m in 'lqn'}
    result['q_minus_n'] = {k:compare(result['n'][k],result['q'][k]) for k in range(8,15)}
else:
    assert mode in ('l','q','n')
    a,b = measure(Path(mode),mode,4),measure(Path('tight'),mode,256)
    result = dict(base=a,tight=b,changes={k:compare(a[k],b[k]) for k in a})
print(json.dumps(result,default=str,indent=2))
