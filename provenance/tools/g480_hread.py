"""Read-only Group 480 AMR initialization check with archived G434 regression."""
from pathlib import Path
import gzip
import hashlib
import json
import re
import sys
from lcdm_g434_density_floor_summary import summarize
from lcdm_compare_start_density_floors import initial_leaves

REF = Path('provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923')


def deck(z=49):
    assert z in (49,99)
    src = (REF/'effective.nml').read_bytes()
    assert hashlib.sha256(src).hexdigest()=='afaa2458a64bcebdbeef98b53c252971568db1e6d64cb8e8f0d06677eff48089'
    text = src.decode().replace("  initfile(5)='ic12'\n",'').replace('levelmax=12','levelmax=11')
    text = f'! Group 480 z{z} two-fluid initialization only\n'+text[text.index('&RUN_PARAMS'):]
    assert text.count('initfile(')==4 and 'levelmax=11' in text and 'ic12' not in text
    for line in ('hydro=.true.','pic=.true.','poisson=.true.','cosmo=.true.','use_fftw=.true.',
                 'nstepmax=0','ic_refmap_fixed=.true.','maxiter_fine=100','abort_on_mg_nonconvergence=.true.',
                 'noutput=1','aout=1.1','tout=1.0d100','foutput=1000000000','fbackup=1000000000',
                 'cooling=.false.','metal=.false.','sink=.false.','eps_star=0.0','rt=.false.',
                 'dust_mass_enabled=.false.','gamma=1.666666666666667d0','use_mond=.false.'):
        assert text.splitlines().count('  '+line)==1
    return text


def check(log,last,z):
    levels = tuple(range(8,last+1))
    for term in ('Run completed','IC/namelist omega_b consistent','IC refinement map fixed',
                 'FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE'):
        assert term in log,term
    assert not re.search(r'ERROR:|FATAL:|Aborting|GRID_CAPACITY_FIXED|GRID_GROW|failed to converge|'
                         r'\b(?:nan|inf|infinity)\b|Floating point exception|segmentation fault|'
                         r'\[RAR_AMR_MAP\] source=density',log,re.I)
    checks = re.findall(r'NaN_CHK[^\n]+',log)
    assert checks and all(re.findall(r'=\s*([+-]?\d+)',line)[:3]==['0']*3 for line in checks)
    d = summarize(log,expected_redshift=z,levels=levels)
    assert d['status']=='detailed'
    leaves = initial_leaves(log,levels)
    assert sum(v/8**i for i,v in leaves.items())==1
    ranks = re.findall(r'npart=\s*(\d+)\s*/\s*(\d+)\s+for PE=\s*(\d+)',log)
    assert len(ranks)==8 and len(set(pe for _,_,pe in ranks))==8
    assert all(0<int(p)<int(cap) for p,cap,_ in ranks)
    assert sum(int(p) for p,_,_ in ranks)==sum(leaves.values())
    for r in d['levels']:
        assert r['dfact']==1 and abs(r['floor']-.1*.0493017/.315)<1e-7
        assert r['leaf_floored']<=leaves[r['level']]
    assert d['levels'][-1]['active_floored']==d['levels'][-1]['leaf_floored']
    return d,leaves


def main():
    z = int(sys.argv[3]) if len(sys.argv)==4 else 49
    if sys.argv[1]=='prepare':
        with gzip.open(REF/'run.log.gz','rt') as f:
            d,leaves = check(f.read(),12,99)
        previous = json.loads((REF/'density_floor_summary.json').read_text())
        assert d['levels']==previous['levels']
        print('Regression passed',sum(leaves.values()))
        Path('effective.nml').write_text(deck(z))
        return
    assert Path('effective.nml').read_text()==deck(z)
    d,leaves = check(Path('run.log').read_text(),11,z)
    raw = json.loads((Path(sys.argv[2])/'audit.json').read_text())
    assert raw['redshift']==z
    for r,a in zip(d['levels'],raw['levels'],strict=True):
        assert r['level']==a['level']
        relative = r['minimum']/(10*r['floor'])-1
        assert a['gas']['minimum']-2e-6<=relative<=a['gas']['maximum']+2e-6
        if r['level']==8:
            assert abs(relative-a['gas']['minimum'])<2e-6
        assert r['active_nonpositive']<=a['gas']['nonpositive']
    d['leaves'] = leaves
    d['particles'] = sum(leaves.values())
    Path('reader.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
