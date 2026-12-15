"""Compare synchronized block velocities with the summed DMO half kicks."""
from pathlib import Path
import sys
import numpy as np
from g480_scale import write


def check(before,after,kick):
    assert np.isfinite(after).all() and np.isfinite(kick).all()
    error = np.abs(after-before-kick)
    scale = max(np.abs(before).max(),np.abs(after).max(),np.abs(kick).max())
    assert scale>0 and error.max()<256*np.finfo(float).eps*scale
    return error.max()/scale


def analyze(base):
    events = [r.split() for r in Path('run.log').read_text().splitlines() if 'G480_SYNC_KICK' in r]
    assert len(events)==13
    rows = []
    for i,(tag,seq,epoch) in enumerate(events,1):
        assert tag=='G480_SYNC_KICK' and int(seq)==i
        file = f'forces_{i:04d}.bin'
        f = np.fromfile(file,dtype='<f8')
        g = np.fromfile(base/file,dtype='<f8')
        v = np.fromfile(f'kicks_{i:04d}.bin',dtype='<f8')
        assert f[0]==v[0]==g[0] and abs(float(epoch)-v[0])<1e-15
        np.testing.assert_allclose(f,g,rtol=1e-12,atol=1e-18)
        f = f[1:].reshape(2930*64,10)
        assert np.all(f[:,0]==8)
        before = f[:,7:]/8
        after,kick = np.split(v[1:].reshape(2930*64,6)/8,2,axis=1)
        residual = check(before,after,kick)
        if i>1:
            assert np.linalg.norm(kick)>0
        rows.append(dict(step=i-1,a=v[0],max_scaled_error=residual,
                         kick_rms=np.sqrt((kick**2).sum(1).mean()),
                         post_rms=np.sqrt((after**2).sum(1).mean())))
    write(Path('sync.csv'),rows)


if __name__=='__main__':
    x = np.array([1.,2.,3.])
    check(x,1.5*x,x/2)
    try:
        check(x,1.5*x,-x/2)
    except AssertionError:
        pass
    else:
        raise AssertionError('Reversed kick accepted')
    analyze(Path(sys.argv[1]))
