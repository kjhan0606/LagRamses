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
rows,summary = [],[]
with np.load(base/'forces.npz') as f:
    for case in read(base/'cases.csv'):
        tag,step,ref = case['tag'],case['step'],case['ref']
        g,s = f[step+'_'+tag]
        for mid in (72,88,104,0):
            idx = np.searchsorted(f['r'],mid+np.array([-32,0,32])) if mid else np.arange(7)
            a,b = g[idx],s[idx]
            pair = common(a,b)
            if not mid:
                assert int(pair is not None)==int(case['passed'])
            row = dict(tag=tag,ref=ref,step=step,height=case['height'],mid=mid,
                       passed=int(pair is not None),lo=pair[0] if pair else '',hi=pair[1] if pair else '')
            if ref=='isolated':
                loss,ml,x,y = solve(a,b)
                assert abs(loss)>1e-8 and (not pair or loss<0)
                row.update(free=int(loss<0),loss=loss,ml=ml,x=x,y=y)
            else:
                row.update(free='',loss='',ml='',x='',y='')
            rows.append(row)
assert len(rows)==1280
for ref,mid in product(('isolated','32','16','8','point'),(72,88,104,0)):
    group = [a for a in rows if a['ref']==ref and a['mid']==mid]
    assert len(group)==64
    passed = [a for a in group if a['passed']]
    lo = max(a['lo'] for a in passed) if len(passed)==64 else 1
    hi = min(a['hi'] for a in passed) if len(passed)==64 else 0
    summary.append(dict(ref=ref,mid=mid,total=len(group),passed=len(passed),
                        lo=lo if lo<=hi else '',hi=hi if lo<=hi else '',
                        free=sum(a['free'] for a in group) if ref=='isolated' else ''))
save('cases.csv',rows)
save('summary.csv',summary)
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
