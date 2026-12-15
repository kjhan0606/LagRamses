"""Verify G480 code-unit accelerations against the unmodified adaptive reader."""
import json
import re
import sys
from pathlib import Path
import numpy as np
from g480_pair import field
from g480_reader import analyze, prepare
from rar_dwarf_rank import write

ROOT = Path('provenance/results')
REF = ROOT/'g480_reader_1758652'
MEMBERS = ROOT/'g480_members_1758840'


def read(path,level):
    data = np.fromfile(path,dtype='<f8')
    assert np.isfinite(data).all() and abs(data[0]-.02)<1.e-7
    rows = data[1:].reshape(2930,64,10)
    count = 8**(level-10)
    assert np.all(rows[:,:,0]==count)
    assert np.all((rows[:,:,1:3]>=0)&(rows[:,:,1:3]<=count))
    return rows/count


def check(ic,level):
    log = Path('run.log').read_text()
    assert log.count('G480_INITIAL_FORCE')==1
    report = analyze(log,True,last=level)
    expected = json.loads(Path('reference.json').read_text())
    for key in ('initial_counts','particle_signature','after_exchange','traced_sites',
                'max_mg_steps','max_mg_error','missing','duplicate'):
        assert json.loads(json.dumps(report[key]))==expected[key],key
    grids = {}
    for i in range(8,level+1):
        before,after = map(int,re.findall(rf'Level\s+{i} has\s+(\d+) grids',log))
        grids[str(i)] = [before,after]
    if level==11:
        assert Path('effective.nml').read_bytes()==(REF/'effective.nml').read_bytes()
        archived = json.loads((REF/'mesh.json').read_text())['control']
        assert grids=={k:[v['initial'],v['final']] for k,v in archived.items()}
    else:
        assert grids==expected['grids']
    report['grids'] = grids
    rows = read('forces.bin',level)
    with np.load(MEMBERS/'labels.npz') as labels:
        cells = labels['xyz']
        v,i = labels['virial_votes'],labels['inner_votes']
    np.testing.assert_array_equal(np.loadtxt(ic/'points.txt'),(cells+.5)/256)
    shift = np.array(json.loads((ic/'audit.json').read_text())['shift_xyz'])
    # Independent spatial registration using pre-kick velocities in GRAFIC order z,y,x.
    w = 2**(level-10)
    velocity = []
    for axis in 'xyz':
        src = field(ic,shift,cells,level,'ic_velc'+axis)
        velocity.append(src.reshape(-1,4,w,4,w,4,w).mean(axis=(2,4,6)).reshape(-1,64))
    x,y = np.stack(velocity,axis=-1).ravel(),rows[:,:,7:].ravel()
    gain = (x@y)/(x@x)
    error = np.linalg.norm(y-gain*x)/np.linalg.norm(y)
    report.update(velocity_gain=float(gain),velocity_relative_residual=float(error))
    assert gain>0 and error<1.e-6,(gain,error)
    regions = dict(full=v>=0,virial_all=v==5,virial_any=v>0,inner_any=i>0,outside=v==0)
    results = []
    for key,select in regions.items():
        data = rows[select]
        g = data[:,:,3:6]
        block_power = (g*g).sum(axis=2)
        variance = data[:,:,6]-block_power
        assert variance.min()>=-1.e-12*block_power.max()
        results.append(dict(region=key,parents=int(select.sum()),fallback_fraction=data[:,:,1].mean(),
                            coarser_fraction=data[:,:,2].mean(),rms=np.sqrt(block_power.mean()),
                            internal_rms=np.sqrt(((g-g.mean(axis=(0,1)))**2).sum(axis=2).mean()),
                            subcell_rms=np.sqrt(variance.mean())))
    write(Path('regions.csv'),results)
    Path('reader.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    mode,source,level = sys.argv[1:]
    ic = Path(source)
    level = int(level)
    if mode=='prepare':
        prepare(ic,True,last=level)
        assert Path('target.xyz').read_bytes()==(ROOT/'g480_reader_1758575/target.xyz').read_bytes()
    else:
        assert mode=='check'
        check(ic,level)
