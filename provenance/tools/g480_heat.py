"""Disaggregate requested and accepted thermal updates by step and AMR level."""
import csv
import json
import math
from pathlib import Path
import sys


def summarize(tag,report,intervals):
    calls = report['thermal']['calls']
    assert not report['thermal']['nonfinite_updates']
    rows = []
    for c,t in zip(calls,intervals,strict=True):
        i = c['level']
        assert t['level']==i and t['end']==c['aexp']
        u = c['energy_unit_erg']
        h,k,v = (u*c[key+'_code'] for key in ('heating_rhs','cooling_rhs','committed_energy'))
        assert min(h,k)>=0 and math.isfinite(h+k+abs(v))
        rows.append((c['step'],i,c['leaf_updates'],t['seconds']*c['leaf_updates']/8**i,h,k,v))
    for step in report['steps']:
        j = step['step']
        subset = [r for r in rows if r[0]==j]
        base, = [r for r in subset if r[1]==8]
        assert math.isclose(base[-1],step['energy']['accepted_erg'],rel_tol=1e-13)
        assert abs(step['energy']['residual_erg'])<=step['energy']['roundoff_allowance_erg']
        for scope in ['all','refined']+sorted({r[1] for r in subset}):
            a = [r for r in subset if scope=='all' or r[1]==scope or (scope=='refined' and r[1]>8)]
            n,w,h,k,v = [math.fsum(col) for col in list(zip(*a))[2:]]
            yield [tag,j,scope,len(a),int(n),w,h,k,h-k,v,v-(h-k),
                   (v-(h-k))/(h+k) if h+k else None]


def run(src,clock):
    control = Path('provenance/results/lcdm_g434_stellar_start_1752802/zoom/audit.json')
    times = json.loads((clock/'clock.json').read_text())
    with open('ledger.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('case step level calls updates code_volume_seconds heating_erg cooling_erg net_rhs_erg accepted_erg difference_erg difference_over_gross'.split())
        for tag,path in [('control',control),('target',src/'zoom/audit.json')]:
            out.writerows(summarize(tag,json.loads(path.read_text()),times[tag]['intervals']))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
