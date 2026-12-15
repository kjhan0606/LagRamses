"""Check a single HDF5 checkpoint and equal-rank replay of Group 480."""
import json
import os
from pathlib import Path
import re
import sys
import h5py
import numpy as np
from g480_deep import config, prepare, census, analyze

snap = Path('output_00001/data_00001.h5')
tight = os.environ.get('G480_TOLERANCE','baseline') == 'tight'


def configuration(restart):
    text = config().replace("  outformat=", "  informat='hdf5'\n  match_aout=.false.\n  outformat=")
    if tight:
        assert text.count('epsilon=1.0d-4') == 1
        text = text.replace('epsilon=1.0d-4','epsilon=1.0d-6')
    if restart:
        return text.replace('nrestart=0','nrestart=1')
    return text.replace('noutput=1','noutput=2').replace('aout=1.1','aout=0.0204,1.1').replace(
        'tout=1.0d100','tout=1.0d100,1.0d100')


def stage(prior,ic):
    assert (prior/'effective.nml').read_text()==config()
    Path('effective.nml').write_text(config())
    prepare(ic,True,2,last=11,mesh=17)
    assert Path('target.xyz').read_bytes()==(prior/'target.xyz').read_bytes()
    for i,path in enumerate([Path('effective.nml'),Path('resume/effective.nml')]):
        path.write_text(configuration(i))
        assert path.read_text()==configuration(i)
        print(path.resolve(),path.read_text(),flush=True)


def inspect(prior):
    assert Path('effective.nml').read_text()==configuration(False)
    assert list(Path('.').glob('output_*'))==[snap.parent]
    log = Path('run.log').read_text()
    expected = json.loads((prior/'evolution.json').read_text())
    data = analyze(log,True,2,last=11,mesh=17)
    assert data['particle_signature']==expected['particle_signature']
    history = census(log,data['initial_counts'])
    for step in (1,2):
        row = expected['history'][str(step)]
        assert history[step]['a']==row['a']
        # Only the original tolerance has a matching no-output control.
        if not tight:
            assert history[step]['bins']=={int(k):v for k,v in row['bins'].items()}
    with h5py.File(snap,'r') as f:
        h = f['header'].attrs
        get = lambda name: np.asarray(h[name]).item()
        assert get('nstep_coarse')==1 and get('ncpu')==8 and get('nlevelmax')==17
        assert abs(get('aexp')-history[1]['a'])<1e-14
        assert abs(get('omega_b')-.04930169880390167)<1e-12
        p = f['particles']
        n = sum(data['initial_counts'].values())
        assert np.asarray(p.attrs['npart_total']).item()==n
        assert p['npart_per_cpu'][:].sum()==n
        ids = p['identity'][:]
        assert ids.shape==(n,) and ids.dtype.kind in 'iu' and ids.min()==1 and ids.max()==n
        assert np.all(np.bincount(ids.astype(np.int64))[1:]==1)
        m = p['mass'][:]
        assert m.shape==(n,) and np.sum(m)==1
        for level,count in data['initial_counts'].items():
            assert np.count_nonzero(m==.5**(3*level))==count
        levels = p['levelp'][:]
        assert levels.shape==(n,) and levels.min()>=8 and levels.max()<=17
        for name in ('x_1','x_2','x_3','v_1','v_2','v_3'):
            arr = p[name][:]
            assert arr.shape==(n,) and np.isfinite(arr).all()
            if name.startswith('x'):
                assert arr.min()>=0 and arr.max()<1
        data.update(bytes=snap.stat().st_size,epoch=get('aexp'),unique_ids=n)
    Path('checkpoint.json').write_text(json.dumps(data,indent=2)+'\n')


def replay(diagnostics=False):
    assert not diagnostics or tight
    assert Path('effective.nml').read_text()==configuration(False)
    assert Path('resume/effective.nml').read_text()==configuration(True)
    log = Path('resume/run.log').read_text()
    for marker in ('HDF5 PART backup files read completed','Restarting at t=','Run completed',
                   'FFT direct solve DONE','FFTW3 CPU direct Poisson solver enabled'):
        assert marker in log,marker
    assert not re.search(r'failed to converge|\b(?:nan|infinity|inf)\b|ERROR:',log,re.I)
    original = Path('run.log').read_text()
    def rows(s):
        return [r.split() for r in s.splitlines() if 'G480_CENSUS' in r and r.split()[1]=='2']
    ref,actual = rows(original),rows(log)
    assert len(ref)==len(actual)==10
    deltas = []
    for x,y in zip(ref,actual):
        assert x[:3]==y[:3] and abs(float(x[3])-float(y[3]))<1e-14
        assert int(y[-1])==0
        deltas.append([int(b)-int(a) for a,b in zip(x[4:9],y[4:9])])
    def energy(text):
        row, = re.findall(r'Main step=\s*2 mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+)',text)
        return list(map(float,row))
    result = dict(bin_delta=deltas,reference=energy(original),restart=energy(log))
    if tight:
        def fine(text):
            pairs = re.findall(r'==> Level=\s*11 Step=\s*(\d+) Error=\s*([\d.E+-]+)',text)
            return [(int(k),float(v)) for k,v in pairs]
        left = fine(original.split('HDF5 output done.',1)[1])
        right = fine(log)
        assert len(left)==len(right)>0 and all(np.isfinite(v) and v>=0 for _,v in left+right)
        delta = np.array(deltas)
        assert not np.any(delta.sum(axis=0))
        result.update(epsilon=1e-6, continuous_l11=left, resumed_l11=right,
                      relative_pass=all(v<=1e-6 for _,v in left+right),
                      minimum_reassignments=int(abs(delta).sum()//2))
    result['strict_pass'] = (not np.any(deltas) and result['reference']==result['restart']
                             and result.get('relative_pass',True))
    Path('replay.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if not diagnostics:
        assert result['strict_pass'],result


if __name__=='__main__':
    mode,*args = sys.argv[1:]
    {'stage':stage,'inspect':inspect,'replay':replay}[mode](*map(Path,args))
