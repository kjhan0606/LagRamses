"""Cross-check both startup templates and stage the G480 L12 thermal fields."""
from pathlib import Path
import json
import math
import sys
from lcdm_g434_metal_layout import stage, uniform_files

ref = Path(__file__).resolve().parents[1]/'results'
levels = range(8,13)


def load(name):
    return json.loads(Path(name).read_text())


def deck():
    low = (ref/'g480_thermal_1763124/zoom/effective.nml').read_text()
    high = (ref/'g434_hllc_1762380/hllc/gate.nml').read_text()
    high = high.replace('Group 434,', 'Group 480,')
    for a,b in [('L8-11 GRAFIC, L12','L8-12 GRAFIC, L13'),
                ("  initfile(4)='ic11'", "  initfile(4)='ic11'\n  initfile(5)='ic12'"),
                ('levelmax=12','levelmax=13'),('rar_birth_level=11','rar_birth_level=12'),
                ('1.96389544121729968d-10','2.45486930152162461d-11')]:
        assert low.count(a)==1
        low = low.replace(a,b)
    assert low==high
    text = high.replace('ngridmax=5000000','ngridmax=8000000').replace('ngridtot=40000000','ngridtot=64000000')
    lines = [s.strip() for s in text.splitlines()]
    for field in ('nstepmax=2','levelmin=8','levelmax=13','noutput=1','aout=1.1','tout=1.0d100',
                  'foutput=1000000000','fbackup=1000000000','ngridmax=8000000','ngridtot=64000000',
                  'npartmax=32000000','nparttot=256000000','pressure_fix=.true.',"riemann='hllc'",
                  'hydro=.true.','use_fftw=.true.','abort_on_mg_nonconvergence=.true.',
                  'rar_birth_level=12','ivar_refine=18','metal=.true.','cooling=.true.',
                  'sink=.false.','rt=.false.','dust_mass_enabled=.false.'):
        assert lines.count(field)==1,field
    cut, = [float(s.split('=')[1].replace('d','e')) for s in lines if s.startswith('mass_cut_refine=')]
    assert math.isclose(cut,2*(1-.04930169880390167/.3149999976158142)/8**12,rel_tol=1e-14)
    return text


def main():
    Path('effective.nml').write_text(deck())
    layout = load(ref/'g480_l12_1758504/forecast.json')['levels']
    assert [r['level'] for r in layout]==list(levels)
    sizes = [56+8*r['size'][2]+4*math.prod(r['size']) for r in layout]
    total = 3*sum(sizes)
    assert total < 8*2**30
    counts = load(ref/'g480_read12_1758889/reader.json')['initial_counts']
    assert sum(counts.values())==110480476
    plan = dict(scalar_bytes=total,leaves=counts,mask_slot=18,levels=list(levels))
    Path('plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    if sys.argv[1]=='test':
        return
    assert sys.argv[1]=='stage'
    reader = load('reader.json')
    assert reader['leaves']==counts and reader['particles']==110480476
    assert reader['gas']['floor_fraction']==0 and reader['max_error']<=1.001e-4
    stage(Path.cwd(),Path(sys.argv[2]),levels=levels)
    for level,expected in zip(levels,sizes,strict=True):
        folder = Path(f'ic{level}')
        assert (folder/'ic_refmap').stat().st_size==expected
        for check in (False,True):
            uniform_files(folder,{1:0.,2:.76,3:.24},check=check)


if __name__=='__main__':
    main()
