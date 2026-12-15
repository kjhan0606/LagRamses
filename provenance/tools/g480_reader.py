"""Audit the one-fluid z49 G480 L11 or L12 reader. No halo selection or evolution inference."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from lcdm_compare_start_density_floors import initial_leaves
from lcdm_g434_metal_pair import initial_particles
from lcdm_g434_phase_check import signatures
from lcdm_g434_trace_density import grid


def prepare(ic, adaptive=False, steps=0, last=11, threshold=8, mesh=None):
    assert last in (11,12)
    mesh = last if mesh is None else mesh
    assert last<=mesh<=18
    assert threshold==8 or (threshold==4 and adaptive and last==11)
    config = Path('effective.nml').read_text()
    cut = '2.3283064365386963d-10' if last==11 else '2.9103830456733704d-11'
    refinement = ('ic_refmap_fixed=.false.',f'm_refine=100*{threshold}.',f'mass_cut_refine={cut}') if adaptive else (
        'ic_refmap_fixed=.true.','m_refine=100*-1.')
    for assignment in (f'nstepmax={steps}','noutput=1','aout=1.1','tout=1.0d100','foutput=1000000000',
                       'fbackup=1000000000','cosmo=.true.','poisson=.true.','pic=.true.',
                       'hydro=.false.','levelmin=8',f'levelmax={mesh}','use_fftw=.true.',
                       'ivar_refine=0','abort_on_mg_nonconvergence=.true.',*refinement):
        assert config.splitlines().count('  '+assignment)==1
    report = json.loads((ic/'audit.json').read_text())
    assert report['points']==2930 and report['redshift']==49
    assert report['levels'][-1]['level']==last
    assert report['levels'][-1]['minimum_buffer_cells']>=4
    assert report['shift_xyz']==[-1,26,-37]
    cells = np.floor(np.loadtxt(ic/'points.txt')*256).astype(int)
    assert len(cells)==len(np.unique(cells,axis=0))==2930
    np.savetxt('target.xyz',(cells+report['shift_xyz'])%256,fmt='%d')
    for i in range(8,last+1):
        path = Path(f'ic{i}')
        assert path.resolve()==(ic/f'ics/level_{i:03d}').resolve()
        for field in ('refmap','poscx','poscy','poscz','velcx','velcy','velcz','deltab'):
            grid(path/f'ic_{field}',49,i)


def analyze(log, adaptive=False, steps=0, last=11, mesh=None):
    assert last in (11,12)
    mesh = last if mesh is None else mesh
    assert last<=mesh<=18
    mode = '[RAR_AMR_MAP] source=density level=' if adaptive else 'IC refinement map fixed:'
    for marker in ('Run completed','IC/namelist omega_b consistent:', mode,
                   'FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE',
                   '[RAR_AMR_MAP] source=ic_refmap level='):
        assert marker in log,marker
    assert not re.search(r'failed to converge|outside initial conditions|\b(?:nan|inf|infinity)\b|ERROR:',log,re.I)
    assert list(map(int,re.findall(r'Main step=\s*(\d+)',log)))==list(range(1,max(steps,1)+1))
    assert abs(float(re.search(r'aexp=\s*([0-9.E+-]+)',log)[1])-.02)<1.e-7
    leaves = initial_leaves(log,range(8,last+1))
    ranks = initial_particles(log,sum(leaves.values()))
    sig = signatures(log,ranks)
    sites, = re.findall(r'G480_SITES (\d+) (\d+) (\d+)',log)
    assert tuple(map(int,sites))==(2930*8**(last-8),0,0)
    for stage in ('loaded','exchanged'):
        lines = re.findall(r'G480_BINS '+stage+r' (\d+) (\d+) (\d+) (\d+) (\d+) (\d+)',log)
        rows = np.array(lines,dtype=np.int64)
        assert rows.shape==(8,6) and sorted(rows[:,0])==list(range(1,9))
        bins = rows[:,1:].sum(axis=0)
        assert bins.tolist()==[leaves[i] for i in range(8,last+1)]+[0]*(12-last)
        assert sum(int(n)*8**(12-i) for i,n in enumerate(bins,8))==8**12
    solves = re.findall(r'Level=\s*(\d+) Step=\s*(\d+) Error=\s*([0-9.E+-]+)',log)
    solved = {int(i) for i,_,_ in solves}
    assert set(range(9,last+1))<=solved<=set(range(9,mesh+1))
    assert all(int(n)<100 and 0<=float(e)<=1.e-4 for _,n,e in solves)
    return dict(initial_counts=leaves,code_mass=1,particle_signature=sig,after_exchange=ranks,
                traced_sites=int(sites[0]),missing=int(sites[1]),duplicate=int(sites[2]),
                max_mg_steps=max(int(n) for _,n,_ in solves),max_mg_error=max(float(e) for _,_,e in solves),
                adaptive=adaptive,scope=f'{steps} coarse steps' if steps else 'initialization and first coarse step, no halo evolution')


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        prepare(Path(sys.argv[2]),'--adaptive' in sys.argv)
    else:
        report = analyze(Path('run.log').read_text(),'--adaptive' in sys.argv)
        Path('reader.json').write_text(json.dumps(report,indent=2)+'\n')
