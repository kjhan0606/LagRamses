"""Infer smooth circular-speed trends separately within each mock spectral hypothesis."""
import numpy as np
from scipy.special import logsumexp,softmax
from scipy.stats import qmc
import rar_paper2_wallaby_mock_velocity as m
import rar_paper2_wallaby_shape as shape

N=m.REFERENCE_COUNT
K=16
class Fit:
    def __init__(self):
        self.groups={}
        self.checks=[]
        self.store={}

    def add(self,name,i,group,curves,radii,field,dispersion,slope,compress,chol,previous):
        x=radii-radii.mean()
        t=(radii-radii[0])/(radii[-1]-radii[0])
        design=np.stack((1-t,t))
        v=np.array([[curves[p][k] for k in ("qumond","nfw")] for p in m.PRIORS])
        line=v.mean(axis=-1,keepdims=True)+(v@x)[...,None]*x/(x@x)
        residual=v-line
        train=residual[:,:,:N]
        ends=line[...,[0,-1]]
        np.testing.assert_allclose(ends@design,line,atol=1e-10)
        lo,hi=np.quantile(ends[:,:,:N].reshape(-1,2),[.005,.995],axis=0)
        lo=np.maximum(5.,lo-10)
        hi+=10
        lo+=max(0.,1.-(lo@design+train).min())
        assert np.all(hi>lo)
        # One common integration measure. Each model's likelihood will
        # reweight these endpoints separately for every mock observation.
        pts=qmc.Sobol(d=2,scramble=True,seed=20261223+i).random_base2(14)[:N*K].reshape(K,N,2)
        points=lo+(hi-lo)*pts
        assert len(np.unique(points.reshape(-1,2),axis=0))==N*K
        lib=np.empty((2,2,K,N,len(chol)))
        tests=np.empty((2,2,2,N,len(chol)))
        for p,prior in enumerate(m.PRIORS):
            for b,key in enumerate(("qumond","nfw")):
                for j in range(K+2):
                    if j<K:
                        speeds=points[j]@design+train[p,b]
                        np.testing.assert_allclose(np.diff(speeds,n=2),np.diff(v[p,b,:N],n=2),atol=1e-10)
                        start=0
                    else:
                        speeds=(v if j==K else line)[p,b,N:]
                        start=N
                    assert speeds.min()>0
                    spectra=np.stack([compress(a,l) for l,a in enumerate(speeds,start)])
                    if j==K:
                        np.testing.assert_allclose(spectra[:,:,0],previous[f"candidate{i}_{prior}_{key}"][N:],atol=1e-9)
                    y=np.linalg.solve(chol,spectra[:,:,1:].reshape(N,-1).T).T
                    if j<K:
                        lib[p,b,j]=y
                    else:
                        tests[j-K,p,b]=y
                    unsupported=[m.streaming_curve(a,radii,field,dispersion[l],slope[l])[1]
                                 for l,a in enumerate(speeds,start)]
                    self.checks.append(dict(name=name,prior=prior,model=key,block=j,min_speed=speeds.min(),
                        max_unsupported=max(unsupported),mean_unsupported=np.mean(unsupported)))
                print(name,prior,key,flush=True)
        data=dict(points=points,lib=lib,tests=tests,true=ends[:,:,N:],lo=lo,hi=hi)
        self.groups.setdefault(group,[]).append((name,data))
        self.store.update({str(i)+"_"+k:a for k,a in data.items()})
        self.store[str(i)+"_meta"]=np.array([name,group])

    def finish(self):
        m.write("checks.csv",self.checks)
        np.savez("library.npz",**self.store)
        score(self.groups)

def score(groups, *, seed=20261224):
    assert len(groups)==5
    rng=np.random.default_rng(seed)
    scores=[]
    recovery=[]
    logs={}
    for group,galaxies in sorted(groups.items()):
        order=rng.permutation(N)
        group_log=np.zeros((4,2,2,2,2,2,N))
        for p in range(2):
            for b in range(2):
                joint=np.zeros((4,2,2,2,N,N))
                for name,data in galaxies:
                    lib=data["lib"]
                    tests=data["tests"]
                    points=data["points"]
                    dim=lib.shape[-1]
                    sign=rng.choice([-1,1],size=(N,1))
                    eps=rng.normal(size=(N,dim))
                    unit=np.eye(dim)
                    for case in range(2):
                        obs=tests[case,p,b,order]*sign+eps
                        for a in range(2):
                            for h in range(2):
                                ll=m.loglikelihood(obs,lib[a,h].reshape(K*N,dim),unit).reshape(N,K,N)
                                for j,k in enumerate((2,4,8,16)):
                                    joint[j,case,a,h]+=logsumexp(ll[:,:k],axis=1)-np.log(k)
                                if case==0 and p==a and b==h:
                                    w=softmax(ll.reshape(N,-1),axis=1)
                                    xy=points.reshape(-1,2)
                                    true=data["true"][p,b,order]
                                    for r,label in enumerate(("inner","outer")):
                                        bias=(w@xy)[:,r]-true[:,r]
                                        cdf=(w*(xy[:,r]<true[:,r,None])).sum(axis=1)
                                        recovery.append(dict(name=name,prior=m.PRIORS[p],model=("qumond","nfw")[b],
                                            endpoint=label,lo=data["lo"][r],hi=data["hi"][r],
                                            outside=np.mean((true[:,r]<data["lo"][r])|(true[:,r]>data["hi"][r])),
                                            median_abs_error=np.median(abs(bias)),median_error=np.median(bias),
                                            coverage90=np.mean((cdf>=.05)&(cdf<=.95)),
                                            median_ess=np.median(1/(w*w).sum(axis=1))))
                group_log[:,:,p,b]=logsumexp(joint,axis=-1)-np.log(N)
        assert np.isfinite(group_log).all()
        logs[group]=group_log
        print("fit",group,flush=True)
    for skip in ["none",*logs]:
        total=sum(a for g,a in logs.items() if g!=skip)
        mix=logsumexp(total,axis=-3)-np.log(2)
        margin=mix[...,0,:]-mix[...,1,:]
        assert margin.shape==(4,2,2,2,N)
        for (j,c,p,b),v in np.ndenumerate(margin[...,0]):
            z=margin[j,c,p,b]
            assert z.shape==(N,) and not np.any(z==0)
            scores.append(dict(omitted=skip,points=(2,4,8,16)[j],case=("original","straight")[c],
                             prior=m.PRIORS[p],source=("qumond","nfw")[b],draws=N,
                             choose_q=int(sum(z>0)),median_log_ratio=np.median(z)))
    m.write("scores.csv",scores)
    m.write("recovery.csv",recovery)
    np.savez("group_logs.npz",**logs)

if __name__=="__main__":
    shape.main(shape.arguments(),Fit())
