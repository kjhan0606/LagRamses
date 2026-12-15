"""Compare stored force samples without interpolation at roundoff-matched epochs."""
from pathlib import Path
import sys
import numpy as np
from g480_series import ROOT, vector, write
from g480_octets import split, check
from g480_local_shear import flags, stats, norm


def read(root,n,level):
    log = (root/'run.log').read_text()
    assert 'G480_BAD_VISITS' not in log and 'Fine multigrid Poisson failed to converge' not in log
    lines = [x.split() for x in log.splitlines() if 'G480_SERIES_FORCE' in x]
    assert len(lines)>=n
    times,fields = [],[]
    for j in range(n):
        tag,k,a,count = lines[j]
        assert tag=='G480_SERIES_FORCE' and int(k)==j+1 and int(count)==2930*8**(level-8)
        raw = np.fromfile(root/f'forces_{j+1:04d}.bin',dtype='<f8')
        assert np.isfinite(raw).all() and abs(raw[0]-float(a))<1e-15
        z = raw[1:].reshape(2930,64,10)/8**(level-10)
        assert np.all(z[:,:,0]==1)
        times.append(raw[0])
        fields.append(z[:,:,3:6].copy())
    assert np.all(np.diff(times)>0)
    return np.array(times),fields


def clock(t,h):
    return np.abs(t-h)<=32*np.finfo(float).eps*t


def main(low,high,n):
    t,x = read(low,n,11)
    h,y = read(high,n,12)
    assert t[0]==h[0] and clock(t,h)[1:].any()
    with np.load(ROOT/'g480_members_1758840/labels.npz') as f:
        regions = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    rows = []
    for region,take in regions.items():
        for k in np.flatnonzero(clock(t,h)):
            a,b = x[k][take],y[k][take]
            g = split(a)['shear']
            d = split(b-a)['shear']
            mask = (flags(low,k)|flags(high,k))[take].ravel()
            if k==0:
                initial = d
                ref = g
                assert not mask.any()
            # Test whether common growth of the L11 shear transports the initial gap.
            scale = (ref*g).sum()/norm(ref)**2
            shifted = norm(d-scale*initial)/norm(g)
            metrics = stats(g,d,initial,mask)
            assert shifted+1e-12>=metrics['after_initial_rms']
            rows.append(dict(region=region,k=k,a11=t[k],a12=h[k],delta_a=h[k]-t[k],
                             vector_rms=vector(a,b)['internal_relative_rms'],
                             growth=scale,after_common_growth=shifted,**metrics))
    write(Path('drift.csv'),rows)


if __name__=='__main__':
    check()
    assert clock(np.array([.02,.02]),np.array([.02+2e-17,.02+1e-14])).tolist()==[True,False]
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
