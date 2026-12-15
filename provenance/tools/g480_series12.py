"""Check L12 census arithmetic and replay the L11 control before starting the series."""
import gzip
import json
from pathlib import Path
import sys
import g480_evolve as evolve
from g480_read12 import configuration, regression
from g480_series import analyze, ROOT


def config():
    c = configuration()
    assert c.count('nstepmax=0')==1 and 'aexp_step_limit' not in c
    return c.replace('initialization only','short evolution').replace(
        'nstepmax=0','nstepmax=12\n  aexp_step_limit=0.025')


def test():
    regression()
    ref = ROOT/'g480_evolve_1758757'
    log = gzip.decompress((ref/'run.log.gz').read_bytes()).decode()
    prev = json.loads((ref/'evolution.json').read_text())
    counts = {int(k):v for k,v in prev['initial_counts'].items()}
    decoded = evolve.history(log,counts)
    assert json.loads(json.dumps(decoded))==prev['history']
    # Split one L11 particle into eight and place four children on L11.
    rows = []
    for k in range(1,13):
        for l in range(8,13):
            b = list(decoded[k]['bins'].get(str(l),[0]*5))
            if l==11:
                b[3]-=1
                b[4]=4
            if l==12:
                b[4]=4
            rows.append(f"G480_CENSUS {k} {l} {decoded[k]['a']} "+' '.join(map(str,b))+' 0')
    counts[11]-=1
    counts[12]=8
    twelve = evolve.history('\n'.join(rows),counts,12)
    assert all(r['finest_on_finest']==.5 and r['mass_code']==1 for r in twelve.values())
    for bad in (rows[:-1],rows+[rows[-1]],rows[:-1]+[rows[-1][:-3]+'3 0']):
        try:
            evolve.history('\n'.join(bad),counts,12)
        except AssertionError:
            continue
        raise AssertionError('Invalid census accepted')
    print(config(),end='')


if __name__=='__main__':
    mode,*args = sys.argv[1:]
    if mode=='test':
        test()
    elif mode=='prepare':
        ic,ctrl = map(Path,args)
        assert (ctrl/'effective.nml').read_text()==configuration()
        Path('effective.nml').write_text(config())
        evolve.prepare(ic,True,12,12)
        assert Path('target.xyz').read_bytes()==(ROOT/'g480_reader_1758575/target.xyz').read_bytes()
    else:
        assert mode=='analyze'
        ctrl,prior = map(Path,args)
        evolve.check(12,config(),json.loads((ctrl/'reader.json').read_text()))
        analyze(prior,12)
