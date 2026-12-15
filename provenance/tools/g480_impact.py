"""Locate threshold sensitivity among fixed L10 blocks of eight equal L11 masses."""
from pathlib import Path
import sys
import numpy as np
from g480_threshold import configuration, settings, ROOT
from g480_match import interpolate, write
from g480_scale import shear


def load(root,n):
    clock,fields = [],[]
    log = (root/'run.log').read_text()
    events = [s.split() for s in log.splitlines() if 'G480_SERIES_FORCE' in s]
    assert len(events)>=n and 'G480_BAD_VISITS' not in log
    for k in range(n):
        raw = np.fromfile(root/f'forces_{k+1:04d}.bin',dtype='<f8')
        tag,j,a,count = events[k]
        assert tag=='G480_SERIES_FORCE' and int(j)==k+1 and int(count)==1500160
        np.testing.assert_allclose(raw[0],float(a),rtol=0,atol=1e-15)
        z = raw[1:].reshape(2930,64,10)/8
        assert np.isfinite(z).all() and np.all(z[:,:,0]==1)
        assert np.all((z[:,:,1:3]>=0)&(z[:,:,1:3]<=1))
        fields.append(z[:,:,1:6].copy())
        clock.append(raw[0])
    assert np.all(np.diff(clock)>0)
    return np.array(clock),fields


def measure(x,y):
    # Flag an entire block when either run uses any fallback or coarser visit.
    flags = (x[:,:,:2]>0).any(2)|(y[:,:,:2]>0).any(2)
    a,b = x[:,:,2:],y[:,:,2:]
    a,b = a-a.mean((0,1)),b-b.mean((0,1))
    power = (a*a).sum()
    diff = b-a
    energy = (diff**2).sum(2)
    bulk = diff.mean(1)
    between = (bulk**2).sum()*a.shape[1]
    within = ((diff-bulk[:,None,:])**2).sum()
    np.testing.assert_allclose(between+within,energy.sum(),rtol=1e-11,atol=1e-30)
    s = shear(a)
    ds = shear(b)-s
    # Subtracting nearly equal gradients loses relative precision near zero.
    # Bound absolute roundoff using the input scale and 64-term contractions.
    atol = 128*np.finfo(a.dtype).eps*max(np.abs(a).max(),np.abs(b).max())
    np.testing.assert_allclose(ds,shear(diff),rtol=1e-10,atol=atol)
    return dict(blocks=flags.size,flagged=int(flags.sum()),parents_flagged=int(flags.any(1).sum()),
                coarse8=x[:,:,1].mean(),coarse4=y[:,:,1].mean(),
                fallback8=x[:,:,0].mean(),fallback4=y[:,:,0].mean(),
                relative=np.sqrt(energy.sum()/power),between=np.sqrt(between/power),
                within=np.sqrt(within/power),flagged_share=energy[flags].sum()/energy.sum() if energy.sum() else None,
                shear_relative=np.linalg.norm(ds)/np.linalg.norm(s))


def test():
    rng = np.random.default_rng(480)
    f = rng.normal(size=(2,64,5))
    f[:,:,:2] = 0
    g = f.copy()
    g[0,:,2]+=2
    g[0,:,0]=.125
    r = measure(f,g)
    assert r['within']<1e-14 and abs(r['flagged_share']-.5)<1e-12
    g[0,:,2]-=2
    g[0,:2,2]+=[1.,-1.]
    r = measure(f,g)
    assert r['between']<1e-14 and r['flagged_share']==1

def run(low,control,n):
    assert (low/'effective.nml').read_text()==configuration()
    assert (control/'effective.nml').read_text()==settings()
    t,x = load(low,n)
    s,y = load(control,n)
    assert t[0]==s[0]
    np.testing.assert_allclose(x[0],y[0],rtol=1e-12,atol=1e-18)
    with np.load(ROOT/'g480_members_1758840/labels.npz') as z:
        v,i = z['virial_votes'],z['inner_votes']
    regions = dict(virial_all=v==5,inner_any=i>0,outside=v==0,full=v>=0)
    rows = []
    for k,a in enumerate(t):
        if a>s[-1]:
            continue
        b,left,right,w = interpolate(s,y,a)
        for region,take in regions.items():
            rows.append(dict(step=k,a=a,region=region,left=left,right=right,weight=w,
                             **measure(x[k][take],b[take])))
    assert len(rows)>=8
    write(Path('impact.csv'),rows)


if __name__=='__main__':
    test()
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
