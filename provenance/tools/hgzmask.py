"""Check the role of stellar coverage at opposing force targets."""
from pathlib import Path
import numpy as np
from lvhis_na import read,save
src = Path('provenance/results')

def common(g,s):
    def terms(a):
        return np.concatenate([a,10**.05*a-a[:,::-1]]).ravel()
    b,d = terms(g),terms(s)
    if np.any((d==0)&(b<0)):
        return None
    lo = max(.5,np.max(-b[d>0]/d[d>0],initial=-np.inf))
    hi = min(.7,np.min(-b[d<0]/d[d<0],initial=np.inf))
    if lo>hi:
        return None
    a = g+.5*(lo+hi)*s
    if a.min()<=0:
        return None
    assert np.max(abs(np.log10(a[:,0]/a[:,1])))<=.050000001
    return lo,hi

base = src/'hgz_1762299'
coverage = {}
for mode,folder in [('sip','hgmask_1762207'),('tan','hgtan_1762213')]:
    for a in read(src/folder/'sectors.csv'):
        if a['name']!='NGC4414':
            continue
        key = (mode,a['key'],a['thick'],int(a['radius']),int(a['side']),int(a['k']))
        value = float(a['frac'])
        assert coverage.setdefault(key,value)==value
rows,summary = [],[]
with np.load(base/'forces.npz') as f:
    for a in read(base/'cases.csv'):
        if a['ref']!='isolated':
            continue
        tag = a['tag']
        mode,band,iso,thick,height,ref = tag.split('_')
        prefix = mode,band+'_'+iso,thick
        g,s = f[a['step']+'_'+tag]
        cov = np.array([[[coverage[prefix+(int(r),side,k)] for k in range(-5,6)]
                         for side in range(2)] for r in f['r']])
        valid = cov.min(axis=1)>=.5
        z = g+.6*s
        assert z.min()>0
        mismatch = np.abs(np.log10(z[:,0]/z[:,1]))
        i,j = np.unravel_index(mismatch.argmax(),mismatch.shape)
        np.testing.assert_allclose(mismatch[i,j],float(a['d6']))
        for policy,use in [('all',np.ones_like(valid)),('pairs',valid),
                           ('directions',np.broadcast_to(valid.all(0),valid.shape))]:
            assert use.sum()>0 and np.all(use.any(axis=1))
            p,q = [b.transpose(0,2,1)[use][:,:,None] for b in (g,s)]
            rows.append(dict(tag=tag,step=a['step'],height=height,policy=policy,
                             pairs=use.sum(),rmax=int(f['r'][i]),kmax=j-5,covered=int(valid[i,j]),
                             passed=int(common(p,q) is not None),worst=mismatch[use].max()))

assert len(rows)==192
for policy in ('all','pairs','directions'):
    for height in ('4','8'):
        group = [a for a in rows if (a['policy'],a['height'])==(policy,height)]
        assert len(group)==32
        summary.append(dict(policy=policy,height=height,passed=sum(a['passed'] for a in group),
                            minimum=min(a['pairs'] for a in group),
                            maximum=max(a['pairs'] for a in group),
                            covered_peak=sum(a['covered'] for a in group),
                            best=min(a['worst'] for a in group),worst=max(a['worst'] for a in group)))
save('summary.csv',summary)
save('cases.csv',rows)
