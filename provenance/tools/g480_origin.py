"""Separate nonpositive internal energies before and after the gravity source."""
from pathlib import Path
import sys
import math
import json
from g480_evolve12 import save, table
from g480_thermal import history, ref, config, summarize, initial_leaves, initial_particles, levels
from g480_pressure_by_step import read
from g480_pfix import pressure
from g480_clock import measure
from lcdm_g434_stellar_start import thermal_difference

base = ref/'g480_twelve_1763185/zoom'
fields = 'leaves old_bad flux_bad kick_bad final_bad flux_new kick_new kick_recovered changed invalid'
energy = 'abs_old_erg abs_flux_erg kick_abs_delta_erg correction_erg gas_code changed_gas_code flux_deficit_erg kick_deficit_erg'


def parse(lines,call,p):
    assert len(lines)==2
    rows = []
    for j,r in enumerate(lines,1):
        assert len(r)==23 and r[0]=='RAR_ORIGIN_V1'
        assert tuple(map(int,r[1:4]))==(call['step'],call['level'],j)
        assert float(r[4])==call['time_code']
        counts = list(map(int,r[5:15]))
        n,a,b,c,d,e,f,g,h,bad = counts
        assert all(0<=x<=n for x in counts) and d==bad==0
        assert max(0,b-a)<=e<=min(b,n-a) and a+e-b<=n-b
        assert c==b+f-g and f<=n-b and g<=b
        values = list(map(float,r[15:]))
        assert all(math.isfinite(x) and x>=0 for x in values)
        assert values[5]<=values[4] and (values[5]>0)==(h>0)
        assert (values[4]>0)==(n>0)
        unit = call['energy_unit_erg']
        vals = [v if i in (4,5) else v*unit for i,v in enumerate(values)]
        rows.append([call['step'],call['level'],j,call['aexp'],*counts,*vals])
    for i,key in [(4,'leaves'),(7,'nonpositive_before'),(8,'nonpositive_after'),(12,'changed')]:
        assert sum(r[i] for r in rows)==int(p[key])
    assert math.isclose(sum(r[17] for r in rows),float(p['added_erg'])+float(p['removed_erg']),rel_tol=1e-10)
    return rows


def totals(rows):
    return {name:math.fsum(r[i] for r in rows) for i,name in enumerate((fields+' '+energy).split(),4)}


def test():
    Path('effective.nml').write_text(config().replace('nstepmax=2','nstepmax=4'))
    first = 'RAR_ORIGIN_V1 0 8 1 2 5 0 2 3 0 2 1 0 3 0 2 3 1 4 10 5 1 2'.split()
    second = 'RAR_ORIGIN_V1 0 8 2 2 3 1 1 0 0 1 0 1 0 0 2 3 1 0 4 0 1 0'.split()
    args = dict(step=0,level=8,time_code=2,aexp=.01,energy_unit_erg=3)
    p = dict(leaves=8,nonpositive_before=3,nonpositive_after=0,changed=3,added_erg=12,removed_erg=0)
    d = totals(parse([first,second],args,p))
    assert d['kick_new']==d['kick_recovered']==1 and d['correction_erg']==12 and d['changed_gas_code']==5
    for i in (3,4,8,9,14,18):
        broken = first.copy()
        broken[i]='9'
        try:
            parse([broken,second],args,p)
        except AssertionError:
            continue
        raise ValueError(i)
    save('test.json',dict(synthetic=True,rejected=6,totals=d))


def run():
    text = Path('effective.nml').read_text()
    assert text==(base/'effective.nml').read_text().replace('nstepmax=12','nstepmax=4')
    log = Path('run.log').read_text()
    old = json.loads((base/'audit.json').read_text())
    reader = json.loads((ref/'g480_hread_1762979/reader.json').read_text())
    assert {str(i):n for i,n in initial_leaves(log,levels).items()}==reader['leaves']
    initial_particles(log,reader['particles'])
    assert json.loads(json.dumps(summarize(log,expected_redshift=99,levels=levels)))==old['initial_density']
    report = history(log,None,4,allow_l13=True,finest=11,expected_particles=reader['particles'])
    report = json.loads(json.dumps(report,allow_nan=False))
    assert report['main']==old['main'][:4]
    for x,y in zip(report['steps'],old['steps'][:4],strict=True):
        assert all(x[k]==y[k] for k in x if k!='energy')
    calls = report['thermal']['calls']
    diff = thermal_difference(calls,[r for r in old['thermal']['calls'] if r['step']<4])
    with open('ic8/ic_deltab','rb') as f:
        clock = measure(f.read(56),text,log,report,11,4)
    save('audit.json',report)
    save('clock.json',clock)
    pressure(log,calls,diff)
    records = [s.split() for s in log.splitlines() if s.strip().startswith('RAR_ORIGIN_V1')]
    assert len(records)==2*len(calls)
    rows = []
    prior = [p for p in read('reference_pressure.csv') if int(p['step'])<4]
    for i,(c,p,q) in enumerate(zip(calls,read('pressure.csv'),prior,strict=True)):
        assert all(math.isclose(float(v),float(q[k]),rel_tol=1e-12) for k,v in p.items())
        rows.extend(parse(records[2*i:2*i+2],c,p))
    table('origin.csv','step level region aexp '+fields+' '+energy,rows)
    summary = {}
    for region in (1,2):
        part = [r for r in rows if r[2]==region]
        s = totals(part)
        times = [t['seconds'] for t in clock['intervals']]
        s['mass_time_fraction'] = (math.fsum(r[19]*t for r,t in zip(part,times,strict=True)) /
                                   math.fsum(r[18]*t for r,t in zip(part,times,strict=True)))
        s['new_after_flux_share'] = s['flux_new']/s['flux_bad'] if s['flux_bad'] else None
        s['gravity_delta_over_abs_flux'] = s['kick_abs_delta_erg']/s['abs_flux_erg']
        s['negative_deficit_share'] = s['kick_deficit_erg']/s['correction_erg'] if s['correction_erg'] else None
        summary[region]=s
    save('summary.json',summary)


if __name__=='__main__':
    assert sys.argv[1] in ('test','run')
    test() if sys.argv[1]=='test' else run()
