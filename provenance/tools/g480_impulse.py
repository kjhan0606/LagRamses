"""Estimate accumulated differential force from synchronous coarse samples."""
from pathlib import Path
import sys
import re
import numpy as np
from g480_series import ROOT, write
from g480_drift import read, clock
from g480_octets import check, split

norm = np.linalg.norm


def times(root,n):
    log = (root/'run.log').read_text()
    events = re.findall(r'G480_SERIES_FORCE\s+(\d+)[^\n]*|Fine step=\s*\d+\s+t=\s*(\S+)',log)
    t = []
    pending = False
    for step,value in events:
        if step:
            assert not pending and int(step)==len(t)+1
            pending = True
        elif pending:
            t.append(float(value))
            pending = False
            if len(t)==n:
                break
    assert len(t)==n and np.all(np.diff(t)>0)
    return np.array(t)


def metrics(t,x,y):
    diff = y-x
    w = np.diff(t).reshape((-1,)+(1,)*(x.ndim-1))
    def integral(u):
        return np.sum(w*(u[:-1]+u[1:])/2,axis=0)
    inc = integral(diff)
    ref = norm(integral(x))
    np.testing.assert_allclose(norm(inc-(integral(y)-integral(x)))/ref,0,atol=1e-13)
    lengths = np.array([norm(a) for a in diff])
    positive = np.dot(np.diff(t),(lengths[:-1]+lengths[1:])/2)
    assert norm(inc)<=positive*(1+1e-12)
    return dict(relative=norm(inc)/ref,coherence=norm(inc)/positive,
                left=norm(np.sum(w*diff[:-1],axis=0))/ref,
                right=norm(np.sum(w*diff[1:],axis=0))/ref,
                endpoint_spread=norm(np.sum(w*np.diff(diff,axis=0),axis=0))/ref)


def main(low,high,n):
    a,x = read(low,n,11)
    b,y = read(high,n,12)
    assert clock(a,b).all()
    t = times(low,n)
    np.testing.assert_array_equal(t,times(high,n))
    with np.load(ROOT/'g480_members_1758840/labels.npz') as f:
        regions = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    rows = []
    for region,take in regions.items():
        for name in ('vector','shear'):
            def transform(field):
                g = field[take]
                return g-g.mean((0,1)) if name=='vector' else split(g)['shear']
            p,q = [np.stack(list(map(transform,s))) for s in (x,y)]
            for k in range(1,n):
                rows.append(dict(region=region,stat=name,step=k,a=a[k],time=t[k],
                                 **metrics(t[:k+1],p[:k+1],q[:k+1])))
    write(Path('impulse.csv'),rows)


if __name__=='__main__':
    check()
    t = np.array([0.,1.,3.])
    u = np.ones((3,1))
    m = metrics(t,u,u+t[:,None])
    np.testing.assert_allclose([m['relative'],m['coherence']],[1.5,1])
    assert metrics(t,u,u+np.array([[1],[-1],[1]]))['coherence']==0
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
