"""Exercise AMR above L11 mass resolution without changing the starting particles."""
from pathlib import Path
import json
import re
import sys
import numpy as np
from g480_evolve import configuration, REF
from g480_reader import prepare, analyze


def config(steps=2):
    assert steps in (2,64,80)
    text = configuration().replace('levelmax=11','levelmax=17').replace('nstepmax=12',f'nstepmax={steps}')
    assert text.count('levelmax=17')==text.count(f'nstepmax={steps}')==1
    assert text.count('initfile(')==4
    return text


def census(log,initial,steps=2):
    groups = {}
    for line in log.splitlines():
        if 'G480_CENSUS' not in line:
            continue
        tag,step,lev,a,*values = line.split()
        row = groups.setdefault(int(step),dict(a=float(a),bins={}))
        assert tag=='G480_CENSUS' and float(a)==row['a'] and int(lev) not in row['bins']
        bins = list(map(int,values))
        assert len(bins)==6 and bins[-1]==0 and min(bins)>=0
        row['bins'][int(lev)] = bins[:-1]
    assert sorted(groups)==list(range(1,steps+1))
    assert .02<groups[1]['a']<groups[2]['a']<.03
    assert np.all(np.diff([groups[k]['a'] for k in sorted(groups)])>0)
    assert groups[steps]['a']<1
    for row in groups.values():
        assert sorted(row['bins'])==list(range(8,18))
        totals = np.sum(list(row['bins'].values()),axis=0)
        assert totals.tolist()==[initial[l] for l in range(8,12)]+[0]
        assert totals@np.array([4096,512,64,8,1])==8**12
        row['above_ic'] = sum(sum(row['bins'][l]) for l in range(12,18))
        row['coarse_above_ic'] = sum(sum(row['bins'][l][:3]) for l in range(12,18))
        row['top_occupied'] = max(l for l,counts in row['bins'].items() if sum(counts))
    return groups


def run(steps=2):
    assert Path('effective.nml').read_text()==config(steps)
    log = Path('run.log').read_text()
    assert re.findall(r'G480_IC_TOP\s+(\d+)\s+(\d+)',log)==[('11','17')]
    ref = json.loads((REF/'reader.json').read_text())
    data = analyze(log,True,steps,last=11,mesh=17)
    assert data['particle_signature']==ref['particle_signature']
    assert log.count('FFT direct solve DONE')>=steps
    data['history'] = census(log,data['initial_counts'],steps)
    data['energy'] = [list(map(float,row)) for row in re.findall(
        r'Main step=\s*\d+ mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+)',log)]
    assert len(data['energy'])==steps and np.isfinite(data['energy']).all()
    data['highest_solve'] = max(map(int,re.findall(r'Level=\s*(\d+) Step=',log)))
    Path('evolution.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        Path('effective.nml').write_text(config())
        prepare(Path(sys.argv[2]),True,2,last=11,mesh=17)
        assert Path('target.xyz').read_bytes()==Path('provenance/results/g480_reader_1758575/target.xyz').read_bytes()
    else:
        assert sys.argv[1]=='analyze'
        run()
