"""Conditional spectral information invariant to exchanging the two fitted trends."""
import numpy as np
from scipy.special import ndtr
import rar_paper2_wallaby_mock_velocity as m
import rar_paper2_wallaby_shape as shape

N = m.REFERENCE_COUNT


def remove(target, nuisance):
    # Per-draw SVD in whitened spectral coordinates, no estimated data covariance.
    _, s, vt = np.linalg.svd(np.stack(nuisance, axis=1), full_matrices=False)
    keep = s > s[:, :1]*1e-11
    coeff = np.einsum('nid,nd->ni',vt,target)*keep
    out = target-np.einsum('ni,nid->nd',coeff,vt)
    assert np.isfinite(out).all()
    assert np.all(np.linalg.norm(out,axis=1) <= np.linalg.norm(target,axis=1)+1e-9)
    return out,keep.sum(axis=1)


class Swap:
    def __init__(self):
        self.rows = []
        self.groups = {}
        self.data = {}
        self.ref = {(r['name'],r['prior'],r['method']):float(r['accuracy']) for r in m.read('reference.csv')}
        assert len(self.ref)==24

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        self.groups[name] = group
        x = radii - radii.mean()
        for p in m.PRIORS:
            v = np.stack([curves[p][k][N:] for k in ('qumond','nfw')])
            lines = v.mean(axis=-1,keepdims=True)+(v@x)[...,None]*x/(x@x)
            raw = []
            unsupported = []
            for j,line in enumerate([lines[0],lines[1],lines.mean(axis=0)]):
                series = []
                for b in range(3):
                    speed = line if b==2 else line+(v[b]-lines[b])
                    assert speed.min()>0
                    np.testing.assert_allclose(np.diff(speed,n=2),0 if b==2 else np.diff(v[b],n=2),atol=1e-10)
                    y = np.stack([compress(a,l) for l,a in enumerate(speed,N)])
                    if j==b and b!=2:
                        key = ('qumond','nfw')[b]
                        np.testing.assert_allclose(y[:,:,0],previous[f'candidate{i}_{p}_{key}'][N:],atol=1e-9)
                    series.append(np.linalg.solve(chol,y[:,:,1:].reshape(N,-1).T).T)
                    unsupported.extend(m.streaming_curve(a,radii,field,dispersion[l],slope[l])[1]
                                       for l,a in enumerate(speed,N))
                raw.append(series)
            # axes: trend, curvature (Q, NFW, straight), draw, spectrum
            a = np.array(raw)
            mid = (a[2,0]+a[2,1])/2
            delta = a[2,0]-a[2,1]
            nuisance = [a[j,b]-a[2,b] for b in (0,1) for j in (0,1)]
            swap, rank = remove(delta,nuisance)
            null, rank0 = remove(delta,nuisance+[a[j,2]-mid for j in range(3)])
            for method,d,r in [('full',a[0,0]-a[1,1],None),('affine',delta,None),
                               ('swap',swap,rank),('neutral',null,rank0)]:
                d2 = (d*d).sum(axis=1)
                if r is not None:
                    score = np.einsum('jbnd,nd->jbn',a-mid,d)
                    for j in range(3):
                        for b in range(2):
                            np.testing.assert_allclose(score[j,b],(.5-b)*d2,atol=1e-7,rtol=1e-8)
                        if method=='neutral':
                            np.testing.assert_allclose(score[j,2],0.,atol=1e-7)
                    assert np.all(d2 <= (delta*delta).sum(axis=1)+1e-8)
                acc = ndtr(np.sqrt(d2)/2).mean()
                if r is None:
                    np.testing.assert_allclose(acc,self.ref[name,p,method],rtol=0,atol=1e-10)
                self.data[name,p,method] = d2
                self.rows.append(dict(name=name,group=group,prior=p,method=method,
                    accuracy=acc,median_distance=np.median(np.sqrt(d2)),
                    median_rank=0 if r is None else np.median(r),max_unsupported_all=max(unsupported)))
            print(name,p,flush=True)

    def finish(self):
        assert len(self.rows)==48 and len(set(self.groups.values()))==5
        m.write('individual.csv',self.rows)
        rows = []
        for p in m.PRIORS:
            for g in ['none']+sorted(set(self.groups.values())):
                for method in ('full','affine','swap','neutral'):
                    total = np.sum([self.data[n,p,method] for n in self.groups if self.groups[n]!=g],axis=0)
                    assert total.shape==(N,) and np.isfinite(total).all()
                    rows.append(dict(prior=p,omit=g,method=method,draws=N,
                                     accuracy=ndtr(np.sqrt(total)/2).mean(),
                                     median_distance=np.median(np.sqrt(total))))
        m.write('joint.csv',rows)


if __name__=='__main__':
    shape.main(shape.arguments(),Swap())
