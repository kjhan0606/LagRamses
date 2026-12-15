"""Measure temporal quadrature errors against direct L11 post-kick increments."""
from pathlib import Path
import sys
import numpy as np
from g480_motion import ROOT, trajectory, norm, split, write, test


def estimate(t,g,v):
    w = np.diff(t).reshape((-1,)+(1,)*(g.ndim-1))
    assert (w>0).all()
    pred = w*(g[1:]+g[:-1])/2
    obs = np.diff(v,axis=0)
    total = v[-1]-v[0]
    residual = pred.sum(axis=0)-total
    np.testing.assert_allclose(norm(residual-(pred-obs).sum(axis=0))/norm(total),0,atol=1.e-12)
    gain = np.sum(pred.sum(axis=0)*total)/norm(total)**2
    return dict(interval_error=norm(pred-obs)/norm(obs),cumulative_error=norm(residual)/norm(total),
                gain=gain,after_gain=norm(pred.sum(axis=0)-gain*total)/norm(total))


def main(path):
    a,t,g,v = trajectory(path,11)
    with np.load(ROOT/'g480_members_1758840/labels.npz') as f:
        regions = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    rows = []
    for region,take in regions.items():
        for mode in ('vector','shear'):
            def project(z):
                u = z[take]
                return u-u.mean((0,1)) if mode=='vector' else split(u)['shear']
            x,y = [np.stack(list(map(project,seq))) for seq in (g,v)]
            for end in (3,12):
                for stride in (1,2,3,4,6,12):
                    if end%stride:
                        continue
                    s = slice(0,end+1,stride)
                    rows.append(dict(region=region,mode=mode,end=end,a=a[end],stride=stride,
                                     **estimate(t[s],x[s],y[s])))
    assert len(rows)==32
    write(Path('cadence.csv'),rows)


if __name__=='__main__':
    test()
    t = np.array([0.,1.,3.])
    g = (1+t[:,None])*np.array([1.,2.])
    v = 4+(t+t*t/2)[:,None]*np.array([1.,2.])
    r = estimate(t,2*g,v)
    np.testing.assert_allclose([r['interval_error'],r['cumulative_error'],r['gain'],r['after_gain']],
                               [1,1,2,0],atol=1.e-14)
    main(Path(sys.argv[1]))
