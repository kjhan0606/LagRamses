"""Exercise AMR above L11 mass resolution without changing the starting particles."""
from pathlib import Path
import json
import re
import sys
import numpy as np
from g480_evolve import configuration, REF
from g480_reader import prepare, analyze


def config():
    text = configuration().replace('levelmax=11','levelmax=17').replace('nstepmax=12','nstepmax=2')
    assert text.count('levelmax=17')==text.count('nstepmax=2')==1
    assert text.count('initfile(')==4
    return text


def census(log,initial):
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
    assert sorted(groups)==[1,2] and .02<groups[1]['a']<groups[2]['a']<.03
    for row in groups.values():
        assert sorted(row['bins'])==list(range(8,18))
        totals = np.sum(list(row['bins'].values()),axis=0)
        assert totals.tolist()==[initial[l] for l in range(8,12)]+[0]
        assert totals@np.array([4096,512,64,8,1])==8**12
        row['above_ic'] = sum(sum(row['bins'][l]) for l in range(12,18))
    return groups


def run():
    assert Path('effective.nml').read_text()==config()
    log = Path('run.log').read_text()
    assert re.findall(r'G480_IC_TOP\s+(\d+)\s+(\d+)',log)==[('11','17')]
    ref = json.loads((REF/'reader.json').read_text())
    data = analyze(log,True,2,last=11,mesh=17)
    assert data['particle_signature']==ref['particle_signature']
    assert log.count('FFT direct solve DONE')>=2
    data['history'] = census(log,data['initial_counts'])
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
