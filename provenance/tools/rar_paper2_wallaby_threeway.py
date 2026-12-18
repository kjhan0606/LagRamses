"""Synthetic three-way spectral likelihood with the same two trend options per class."""
import numpy as np
from scipy.special import logsumexp
import rar_paper2_wallaby_mock_velocity as m
import rar_paper2_wallaby_shape as shape

N=m.REFERENCE_COUNT
LABELS=('qumond','nfw','straight')
SEED=18261219


def logmix(y,mu):
    # Equal weights on both possible spin signs and on the two lines.
    # Omit the common data norm and Gaussian normalization.
    assert mu.shape[:3]==(2,3,N)
    a=mu.reshape(-1,mu.shape[-1])
    dot=y@a.T
    ll=np.logaddexp(dot,-dot)-.5*(a*a).sum(axis=1)
    ll=ll.reshape(len(y),2,3,N)
    return np.logaddexp(ll[:,0],ll[:,1])-np.log(4.)


def check():
    rng=np.random.default_rng(7)
    a=rng.normal(size=(2,3,N,4))
    y=rng.normal(size=(4,4))
    ref=logsumexp(np.stack([-.5*((y[:,None,None,:]-s*t)**2).sum(-1)
                       for t in a for s in (-1,1)]),axis=0)-np.log(4.)
    actual=logmix(y,a)
    np.testing.assert_allclose(actual,ref+.5*(y*y).sum(1)[:,None,None],atol=1e-12)
    np.testing.assert_allclose(actual,logmix(-y,a[::-1]),atol=1e-12)


class Three:
    def __init__(self):
        self.cases={}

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
        assert cube.shape[:4]==(2,3,3,2*N)
        self.cases[name]=(group,cube)
        print(name,flush=True)

    def finish(self):
        rng=np.random.default_rng(SEED)
        groups=sorted({g for g,cube in self.cases.values()})
        assert len(groups)==5 and len(self.cases)==6 and N==768
        # For each input stellar prior, generate nine paired tests. Each uses
        # the same nuisance draw, spin and noise for all trend/shape pairs.
        # The midpoint trend is excluded from the reference library.
        rows=[]
        allscores={}
        for p,prior in enumerate(m.PRIORS):
            blocks=[]
            for group in groups:
                idx=N+rng.permutation(N)
                joint=np.zeros((3,3,N,2,3,N))
                for g,cube in self.cases.values():
                    if g!=group:
                        continue
                    spin=rng.choice([-1.,1.],size=(N,1))
                    noise=rng.standard_normal((N,cube.shape[-1]))
                    for trend in range(3):
                        for truth in range(3):
                            y=cube[p,trend,truth][idx]*spin+noise
                            for lib in range(2):
                                joint[trend,truth,:,lib]+=logmix(y,cube[lib,:2,:,:N])
                # Share the nuisance draw inside each distance group.
                blocks.append(logsumexp(joint,axis=-1)-np.log(N))
                del joint
            total=sum(blocks)
            for omit in ['none',*groups]:
                a=total if omit=='none' else total-blocks[groups.index(omit)]
                # A single stellar prescription across the whole survey.
                scores=logsumexp(a,axis=-2)-np.log(2.)
                assert scores.shape==(3,3,N,3) and np.isfinite(scores).all()
                allscores[f'p{p}_omit_{omit}']=scores
                for j,line in enumerate(LABELS[:2]+('midpoint',)):
                    for t,label in enumerate(LABELS):
                        x=scores[j,t]
                        winners=x.argmax(axis=-1)
                        counts=np.bincount(winners,minlength=3)
                        assert counts.sum()==N
                        rows.append(dict(prior=prior,omit=omit,trend=line,truth=label,
                            q=int(counts[0]),nfw=int(counts[1]),straight=int(counts[2]),
                            forced_q=int(sum(x[:,0]>x[:,1])),
                            median_q_nfw=np.median(x[:,0]-x[:,1])))
        assert len(rows)==108
        m.write('confusion.csv',rows)
        np.savez_compressed('scores.npz',**allscores)


if __name__=='__main__':
    check()
    shape.main(shape.arguments(),Three())
