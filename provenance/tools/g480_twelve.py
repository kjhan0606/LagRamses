"""Reproduce Group 480 startup and extend through the first scheduled remap."""
import csv
import json
from pathlib import Path
import sys
from g480_thermal import (config, ref, levels, summarize, initial_leaves,
                          initial_particles, history)
from lcdm_g434_stellar_start import thermal_difference
from g480_clock import measure
from g480_heat import summarize as ledger


def save(name, value):
    Path(name).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')


def check(src, n):
    deck = (src/'effective.nml').read_text()
    assert deck == config().replace('nstepmax=2', f'nstepmax={n}')
    log = (src/'run.log').read_text()
    base = json.loads((ref/'g480_hread_1762979/reader.json').read_text())
    density = summarize(log, expected_redshift=99, levels=levels)
    assert density['status']=='detailed' and density['total_leaf_added_mass_msun']==0
    leaves = initial_leaves(log, levels)
    assert {str(k):v for k,v in leaves.items()}==base['leaves']
    initial_particles(log, sum(leaves.values()))
    report = history(log,None,n,allow_l13=True,finest=11,expected_particles=base['particles'])
    report['initial_density'] = density
    report = json.loads(json.dumps(report, allow_nan=False))
    old = json.loads((ref/'g480_thermal_1763124/zoom/audit.json').read_text())
    if n==2:
        assert report==old
    assert report['initial_density']==old['initial_density']
    assert report['main'][:2]==old['main']
    for a,b in zip(report['steps'][:2],old['steps'],strict=True):
        assert {k:v for k,v in a.items() if k!='energy'}=={k:v for k,v in b.items() if k!='energy'}
    diff = thermal_difference([c for c in report['thermal']['calls'] if c['step']<2],
                              old['thermal']['calls'])
    with (src/'ic8/ic_deltab').open('rb') as f:
        clock = measure(f.read(56),deck,log,report,11,n)
    rows = list(ledger('target',report,clock['intervals']))
    save('audit.json',report)
    save('clock.json',clock)
    with open('ledger.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('case step level calls updates code_volume_seconds heating_erg cooling_erg net_rhs_erg accepted_erg difference_erg difference_over_gross'.split())
        out.writerows(rows)
    save('summary.json', dict(steps=n, redshift=report['steps'][-1]['redshift'],
        replay_max_relative_energy=diff, clock_relative=clock['relative_total'],
        max_clock_interval=clock['max_interval'], proper_Myr=clock['solver_Myr'],
        updates=sum(r[4] for r in rows if r[2]=='all'),
        max_relative_drift={key:max(abs(s['relative_drift'][key]) for s in report['steps'])
                            for key in report['steps'][0]['relative_drift']},
        max_difference_over_gross={k:max(abs(r[-1]) for r in rows if r[2]==k)
                                   for k in ('all','refined')}))


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        check(Path(sys.argv[2]),2)
        Path('effective.nml').write_text(config().replace('nstepmax=2','nstepmax=12'))
    else:
        assert sys.argv[1]=='verify'
        check(Path.cwd(),12)
