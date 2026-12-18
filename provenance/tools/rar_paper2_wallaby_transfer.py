"""Freeze one linear spectral filter per galaxy, estimate spin from orthogonal data."""
from itertools import product
import numpy as np
from scipy.special import ndtr
import rar_paper2_wallaby_mock_velocity as m
import rar_paper2_wallaby_shape as shape
from rar_paper2_wallaby_swap import remove, N


def train(trainset, neutral):
    # Dimensions: prior, trend, curvature, training draw, whitened channel.
    assert trainset.shape[:4]==(2,3,3,N)
    mean = trainset.mean(axis=(0,3))
    mid = (mean[2,0]+mean[2,1])/2
    delta = mean[2,0]-mean[2,1]
    nuisance = [mean[j,b]-mean[2,b] for j in range(2) for b in range(2)]
    if neutral:
        nuisance.extend(mean[j,2]-mid for j in range(3))
    centred = trainset-trainset.mean(axis=(0,3),keepdims=True)
    y = centred.reshape(-1,len(mid))
    L = np.linalg.cholesky(np.eye(len(mid))+y.T@y/len(y))
    target = np.linalg.solve(L,delta)
    dirs = np.linalg.solve(L,np.stack(nuisance).T).T
    d, _ = remove(target[None,:],[x[None,:] for x in dirs])
    w = np.linalg.solve(L.T,d[0])
    np.testing.assert_allclose(np.array(nuisance)@w,0,atol=1e-9)
    np.testing.assert_allclose(delta@w,d[0]@d[0],atol=1e-9)
    # Independent unit-variance noise in the sign proxy and the score.
    spin = mid-w*(mid@w)/(w@w)
    spin /= np.linalg.norm(spin)
    assert abs(spin@w)<1e-10
    return w,mid@w,spin


class Transfer:
    def __init__(self):
        self.records = {}
        self.filters = {}

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        x = radii-radii.mean()
        cube = []
        for p in m.PRIORS:
            v = np.stack([curves[p][k] for k in ('qumond','nfw')])
            lines = v.mean(axis=-1,keepdims=True)+(v@x)[...,None]*x/(x@x)
            raw = []
            for j,line in enumerate([lines[0],lines[1],lines.mean(axis=0)]):
                series = []
                for b in range(3):
                    speed = line if b==2 else line+(v[b]-lines[b])
                    assert speed.min()>0
                    np.testing.assert_allclose(np.diff(speed,n=2),0 if b==2 else np.diff(v[b],n=2),atol=1e-10)
                    y = np.stack([compress(a,l) for l,a in enumerate(speed)])
                    if j==b and b!=2:
                        key = ('qumond','nfw')[b]
                        np.testing.assert_allclose(y[:,:,0],previous[f'candidate{i}_{p}_{key}'],atol=1e-9)
                    series.append(np.linalg.solve(chol,y[:,:,1:].reshape(2*N,-1).T).T)
                raw.append(series)
            # axes: trend, curvature (Q, NFW, straight), draw, spectrum
            a = np.array(raw)
            cube.append(a)
        cube = np.array(cube)
        for method in ('swap','neutral'):
            w,c,spin = train(cube[:,:,:,:N,:],method=='neutral')
            self.filters[f'g{i}_{method}'] = np.stack([w,spin,np.full_like(w,c)])
            test = cube[:,:,:,N:,:]
            self.records[name,method] = (group,test@w,ndtr(test@spin),c,w@w)
        print(name,flush=True)

    def finish(self):
        np.savez('filters.npz',**self.filters)
        rows = []
        for method in ('swap','neutral'):
            entries = [a for (_,k),a in self.records.items() if k==method]
            groups = sorted(set(a[0] for a in entries))
            assert len(groups)==5 and len(entries)==6
            for omit in ['none',*groups]:
                selected = [a for a in entries if a[0]!=omit]
                v,p = [np.stack([a[j] for a in selected]) for j in (1,2)]
                c = sum(a[3] for a in selected)
                sigma = np.sqrt(sum(a[4] for a in selected))
                # Integrate over all possible errors in the inferred rotation signs.
                prob = np.zeros_like(v[0])
                norm = np.zeros_like(prob)
                for signs in product((-1,1),repeat=len(selected)):
                    s = np.array(signs)[:,None,None,None,None]
                    weight = np.where(s>0,p,1-p).prod(axis=0)
                    prob += weight*ndtr(((v*s).sum(axis=0)-c)/sigma)
                    norm += weight
                np.testing.assert_allclose(norm,1.,atol=1e-12,rtol=0)
                for j,prior in enumerate(m.PRIORS):
                    for scenario,(q,h) in dict(original=(0,1),swapped=(1,0),midpoint=(2,2),
                                               q_line=(0,0),nfw_line=(1,1)).items():
                        tq,tn = prob[j,q,0].mean(),1-prob[j,h,1].mean()
                        rows.append(dict(method=method,omit=omit,prior=prior,scenario=scenario,
                            q_correct=tq,nfw_correct=tn,balanced=(tq+tn)/2,
                            straight_q=prob[j,q,2].mean(),straight_h=prob[j,h,2].mean(),
                            max_mean_spin_error=max((1-p[:,j]).mean(axis=-1).flat)))
        assert len(rows)==120
        m.write('transfer.csv',rows)


if __name__=='__main__':
    shape.main(shape.arguments(),Transfer())
