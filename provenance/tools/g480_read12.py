"""First adaptive L12 DMO step with a cross-check against the L11 log."""
import gzip
import json
from pathlib import Path
import re
import sys
import numpy as np
from g480_reader import prepare, analyze

REF = Path('provenance/results/g480_reader_1758652')


def configuration():
    cfg = (REF/'effective.nml').read_text()
    for old,new in [
        ('L11','L12'),('levelmax=11','levelmax=12'),
        ("initfile(4)='ic11'", "initfile(4)='ic11'\n  initfile(5)='ic12'"),
        ('mass_cut_refine=2.3283064365386963d-10','mass_cut_refine=2.9103830456733704d-11'),
        ('ngridmax=5000000','ngridmax=8000000'),('ngridtot=40000000','ngridtot=64000000')]:
        assert cfg.count(old)==1
        cfg = cfg.replace(old,new)
    return cfg


def regression():
    baseline = analyze(gzip.decompress((REF/'run.log.gz').read_bytes()).decode(),True)
    assert json.loads(json.dumps(baseline))==json.loads((REF/'reader.json').read_text())
    assert '  nstepmax=0\n' in configuration()


def check():
    assert Path('effective.nml').read_text()==configuration()
    log = Path('run.log').read_text()
    report = analyze(log,True,last=12)
    levels = range(8,13)
    bins = {}
    for line in log.splitlines():
        if 'G480_CENSUS' not in line:
            continue
        tag,step,lev,a,*values = line.split()
        assert tag=='G480_CENSUS' and step=='1' and int(lev) not in bins
        assert .02<float(a)<.03 and len(values)==6 and int(values[-1])==0
        bins[int(lev)] = list(map(int,values[:-1]))
    assert sorted(bins)==list(levels)
    matrix = np.asarray([bins[l] for l in levels])
    assert matrix.min()>=0
    np.testing.assert_array_equal(matrix.sum(axis=0),[report['initial_counts'][l] for l in levels])
    report['first_step_bins'] = bins
    report['grids'] = {}
    for lev in levels:
        before,after = map(int,re.findall(rf'Level\s+{lev} has\s+(\d+) grids',log))
        assert min(before,after)>0
        report['grids'][lev] = [before,after]
    Path('reader.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    regression()
    if sys.argv[1]=='prepare':
        d = json.loads(Path('displaced.json').read_text())
        assert d['level']==12
        target = d['regions']['5']
        assert target['sites']==2930*4096 and target['minimum_layers']>=0
        for key in ('outside_rectangle','outside_mask','incomplete_cic'):
            assert target[key]==0
        Path('effective.nml').write_text(configuration())
        prepare(Path(sys.argv[2]),True,last=12)
        assert Path('target.xyz').read_bytes()==Path('provenance/results/g480_reader_1758575/target.xyz').read_bytes()
    elif sys.argv[1]=='check':
        check()
    else:
        assert sys.argv[1]=='regression'
        print(configuration())
