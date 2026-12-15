"""Validate short evolution through the first scheduled load redistribution."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from g480_reader import prepare, analyze

STEPS = 12
REF = Path('provenance/results/g480_reader_1758652')


def configuration():
    template = (REF/'effective.nml').read_text()
    assert template.count('nstepmax=0')==1
    return template.replace('initialization only','short evolution').replace(
        'nstepmax=0','nstepmax=12\n  aexp_step_limit=0.025')


def history(log,initial,last=11):
    assert last in (11,12)
    levels = list(range(8,last+1))
    # A row gives counts by original mass bin on one current tree level.
    data = {}
    for line in log.splitlines():
        if 'G480_CENSUS' not in line:
            continue
        tag,step,level,scale,*values = line.split()
        assert tag=='G480_CENSUS' and len(values)==6
        row = data.setdefault(int(step),dict(a=float(scale),bins={}))
        assert float(scale)==row['a'] and level not in row['bins']
        counts = list(map(int,values))
        assert min(counts)>=0 and counts[-1]==0
        row['bins'][level] = counts[:-1]
    assert sorted(data)==list(range(1,STEPS+1))
    previous = .02
    for step in sorted(data):
        row = data[step]
        assert sorted(map(int,row['bins']))==levels
        bins = np.array([row['bins'][str(i)] for i in levels],dtype=np.int64)
        total = bins.sum(axis=0)
        row['mass_code'] = float(total@np.array([4096,512,64,8,1]))/8**12
        row['particles'] = int(total.sum())
        assert row['mass_code']==1 and total.tolist()==[initial[i] for i in levels]+[0]*(12-last)
        row['finest_on_finest'] = float(bins[-1,last-8]/total[last-8])
        row['coarse_on_finest'] = int(bins[-1,:last-8].sum())
        assert previous<row['a']<1
        previous=row['a']
    return data


def check(last=11,expected=None,reference=None):
    log = Path('run.log').read_text()
    assert Path('effective.nml').read_text()==(configuration() if expected is None else expected)
    report = analyze(log,True,STEPS,last=last)
    ref = json.loads((REF/'reader.json').read_text()) if reference is None else reference
    assert report['particle_signature']==ref['particle_signature']
    report['history'] = history(log,report['initial_counts'],last)
    if last==12:
        # The reader used a different expansion step. Compare before the drift.
        assert {str(k):v for k,v in report['initial_counts'].items()}==ref['initial_counts']
    report['grid_counts'] = {}
    for l in range(8,last+1):
        counts = list(map(int,re.findall(rf'Level\s+{l} has\s+(\d+) grids',log)))
        assert len(counts)==STEPS+1 and min(counts)>0
        report['grid_counts'][l] = counts
    report['energy'] = [list(map(float,r)) for r in re.findall(
        r'Main step=\s*\d+ mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+)',log)]
    assert len(report['energy'])==STEPS and np.isfinite(report['energy']).all()
    assert log.count('FFT direct solve DONE')>=STEPS
    Path('evolution.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        Path('effective.nml').write_text(configuration())
        prepare(Path(sys.argv[2]),True,STEPS)
        assert Path('target.xyz').read_bytes()==Path('provenance/results/g480_reader_1758575/target.xyz').read_bytes()
    else:
        check()
