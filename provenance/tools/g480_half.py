"""Matched-epoch timestep sensitivity of pressure work in the Group 480 zoom."""
import json
import math
from pathlib import Path
import sys

from g480_clock import measure
from g480_evolve12 import save, table
from g480_heat import summarize as ledger
from g480_pfix import pressure
from g480_pressure_by_step import compare, read
from g480_thermal import config, history, initial_leaves, initial_particles, levels, ref, summarize

base = ref/'g480_twelve_1763185/zoom'
# In the matter-dominated limit the integration coordinate varies as -1/sqrt(a).
# Choose two multiplicative changes to reproduce one old endpoint, then measure it.
limit = 2*(1-math.sqrt(1-.1/2))


def deck():
    original = (base/'effective.nml').read_text()
    assert original == config().replace('nstepmax=2','nstepmax=12')
    assert 'aexp_step_limit' not in original and original.count('nstepmax=12')==1
    return original.replace('nstepmax=12',f'nstepmax=8\n  aexp_step_limit={limit:.17e}'.replace('e-02','d-02'))


def aggregate(report, clock, rows, width):
    groups = [[] for _ in range(4)]
    calls = report['thermal']['calls']
    for c,t,r in zip(calls,clock['intervals'],rows,strict=True):
        i = c['level']
        assert i==int(r['level'])==t['level'] and c['step']==int(r['step'])
        assert c['aexp']==t['end']==float(r['aexp']) and int(r['leaves'])==c['leaf_updates']
        assert int(r['nonpositive_after'])==0 and 0<=int(r['changed'])<=int(r['leaves'])
        k = c['step']//width
        if k>=4:
            continue
        volume_time = t['seconds']/8**i
        groups[k].append((i,t['seconds'],volume_time*int(r['leaves']),volume_time*int(r['changed']),
                          float(r['added_erg']),float(r['removed_erg']),float(r['gross_thermal_erg'])))
    for k,group in enumerate(groups):
        duration = math.fsum(x[1] for x in group if x[0]==8)
        end = report['steps'][(k+1)*width-1]['aexp']
        assert sum(x[0]==8 for x in group)==width
        assert math.isclose(math.fsum(x[2] for x in group),duration,rel_tol=1e-10)
        for label in ('box','base','refined'):
            part = [r for r in group if label=='box' or (label=='base')==(r[0]==8)]
            vol,affected,added,removed,gross = map(math.fsum,list(zip(*part))[2:])
            assert 0<=affected<=vol and gross>0
            yield [k,label,end,duration,vol/duration,affected/vol,added,removed,gross,(added+removed)/gross]


def run(test):
    if test:
        Path('effective.nml').write_text(deck())
        baseline = json.loads((base/'audit.json').read_text())
        clock = json.loads((base/'clock.json').read_text())
        rows = [dict(level=c['level'],step=c['step'],aexp=c['aexp'],leaves=c['leaf_updates'],
                 changed=c['leaf_updates'],nonpositive_after=0,added_erg=1,removed_erg=0,gross_thermal_erg=1)
                for c in baseline['thermal']['calls']]
        check = list(aggregate(baseline,clock,rows,1))
        assert len(check)==12 and all(r[5]==1 and r[-1]==1 for r in check)
        save('test.json',dict(aexp_step_limit=limit,reference_endpoints=[r[2] for r in check[::3]],
                              synthetic_all_changed=True,box_checks=len(check)//3))
        return
    assert Path('effective.nml').read_text()==deck()
    log = Path('run.log').read_text()
    reader = json.loads((ref/'g480_hread_1762979/reader.json').read_text())
    density = summarize(log, expected_redshift=99, levels=levels)
    assert density['status']=='detailed' and density['total_leaf_added_mass_msun']==0
    assert {str(i):v for i,v in initial_leaves(log,levels).items()}==reader['leaves']
    initial_particles(log,reader['particles'])
    report = history(log,None,8,allow_l13=True,finest=11,expected_particles=reader['particles'])
    report['initial_density'] = density
    with open('ic8/ic_deltab','rb') as f:
        clock = measure(f.read(56),deck(),log,report,11,8)
    save('audit.json',report)
    save('clock.json',clock)
    pressure(log,report['thermal']['calls'])
    table('ledger.csv','case step level calls updates code_volume_seconds heating_erg cooling_erg net_rhs_erg accepted_erg difference_erg difference_over_gross',
          ledger('half',report,clock['intervals']))
    rows = read('pressure.csv')
    compare(rows,read('ledger.csv'),steps=8)
    fine = list(aggregate(report,clock,rows,2))
    baseline = json.loads((base/'audit.json').read_text())
    oldclock = json.loads((base/'clock.json').read_text())
    old = list(aggregate(baseline,oldclock,read('reference_pressure.csv'),1))
    comparisons = []
    for a,b in zip(old,fine,strict=True):
        assert a[:2]==b[:2]
        assert abs(b[2]/a[2]-1)<2e-5 and abs(b[3]/a[3]-1)<2e-4, (a,b)
        comparisons.append([*a[:2],a[2],b[2],b[3]/a[3]-1,a[4],b[4],a[5],b[5],
                            a[6]-a[7],b[6]-b[7],a[8],b[8],a[9],b[9]])
    table('epochs.csv','interval region a_old a_half relative_duration volume_old volume_half changed_old changed_half net_erg_old net_erg_half thermal_old thermal_half gross_ratio_old gross_ratio_half',comparisons)


if __name__=='__main__':
    assert sys.argv[1] in ('test','run')
    run(sys.argv[1]=='test')
