"""Stage and check the two-step Group 480 pre-collapse HLLC experiment."""
import gzip
import json
from pathlib import Path
import sys
from lcdm_g434_metal_layout import stage,uniform_files
from lcdm_g434_stellar_history import history
from lcdm_g434_density_floor_summary import summarize
from lcdm_g434_metal_pair import initial_particles
from lcdm_compare_start_density_floors import initial_leaves

ref = Path(__file__).resolve().parents[1]/'results'
control = ref/'g434_hllc_1762380/hllc'
levels = range(8,12)


def config():
    s = (control/'gate.nml').read_text()
    cut = 2*(1-.04930169880390167/.3149999976158142)/8**11
    for old,new in [('Group 434, z=99, L8-12 GRAFIC, L13','Group 480, z=99, L8-11 GRAFIC, L12'),
                    ("  initfile(5)='ic12'\n",''),('levelmax=13','levelmax=12'),
                    ('rar_birth_level=12','rar_birth_level=11'),
                    ('2.45486930152162461d-11',format(cut,'.17e').replace('e','d'))]:
        assert s.count(old)==1,old
        s = s.replace(old,new)
    lines = [line.strip() for line in s.splitlines()]
    for row in ('nstepmax=2','noutput=1','aout=1.1','tout=1.0d100','foutput=1000000000',
                'fbackup=1000000000','levelmin=8','levelmax=12',"riemann='hllc'",'cooling=.true.',
                'haardt_madau=.true.','metal=.true.','eps_star=0.01','rar_birth_level=11',
                'ivar_refine=18','sink=.false.','dust_mass_enabled=.false.','rt=.false.',
                'cosmo=.true.','hydro=.true.','pic=.true.','poisson=.true.','use_fftw=.true.',
                'abort_on_mg_nonconvergence=.true.','ic_refmap_fixed=.false.','m_refine=100*8.0d0'):
        assert lines.count(row)==1,row
    return s


def prepare(ic):
    old = control/'two_step'
    with gzip.open(old/'run.log.gz','rt') as f:
        report = history(f.read(),None,2,allow_l13=True)
    assert json.loads(json.dumps(report))==json.loads((old/'audit.json').read_text())
    stage(Path.cwd(),ic,levels=levels)
    size = 0
    for l in levels:
        folder = Path(f'ic{l}')
        fractions = {1:0.,2:.76,3:.24}
        uniform_files(folder,fractions)
        uniform_files(folder,fractions,check=True)
        size += 3*(folder/'ic_refmap').stat().st_size
    assert size<2**30
    Path('effective.nml').write_text(config())
    Path('stage.json').write_text(json.dumps(dict(g434_regression=True,scalar_bytes=size,
        input_levels=list(levels),mask_slot=18),indent=2)+'\n')


def audit():
    assert Path('effective.nml').read_text()==config()
    log = Path('run.log').read_text()
    base = json.loads((ref/'g480_hread_1762979/reader.json').read_text())
    d = summarize(log,expected_redshift=99,levels=levels)
    assert d['status']=='detailed' and d['total_leaf_added_mass_msun']==0
    leaves = initial_leaves(log,levels)
    assert {str(k):v for k,v in leaves.items()}==base['leaves']
    initial_particles(log,sum(leaves.values()))
    report = history(log,None,2,allow_l13=True,finest=11,expected_particles=base['particles'])
    report['initial_density'] = d
    Path('audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        prepare(Path(sys.argv[2]))
    else:
        assert sys.argv[1]=='verify'
        audit()
