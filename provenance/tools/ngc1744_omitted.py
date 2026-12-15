"""Paired, omitted-template model decisions in NGC 1744 forecasts."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from ngc1744_increment import library, features, covariance, score, VARIANTS, D, save

N = 8192
SEED = 1759104


def encode(u,C):
    z,t = features(u)
    a = np.linalg.solve(np.linalg.cholesky(C),t).ravel()
    b = np.linalg.solve(np.linalg.cholesky(D@C@D.T),D@z)
    return np.r_[a,b]


def margin(y,q,h):
    # Uniform mixtures within each class and equal prior mass for the two classes.
    def logp(lib):
        return logsumexp(y@lib.T-.5*(lib*lib).sum(1),axis=1)-np.log(len(lib))
    return logp(q)-logp(h)


def decisions(target,q,h,noise,sigma,is_q):
    y = target/sigma+noise
    def test(n):
        return margin(y[:,:n],q[:,:n]/sigma,h[:,:n]/sigma)>0
    first = test(12)==is_q
    joint = test(16)==is_q
    return np.array([first.sum(),joint.sum(),(~first&joint).sum(),(first&~joint).sum()])


def run():
    data,picks = library()
    rng = np.random.default_rng(SEED)
    noise = rng.standard_normal((4,7,N,16))
    records = []
    summary = []
    for rho in (0.,np.exp(-1.)):
        C = rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        W,B = covariance(rho)
        for mode in ('selected','paired_at_q'):
            vectors = []
            for c in 'ABCD':
                qt = picks[c,'sphere'][0]
                q = data[c,'sphere','q',*qt]
                group = [encode(q,C)]
                for variant in VARIANTS:
                    ht = qt if mode=='paired_at_q' else picks[c,variant][1]
                    h = data[c,variant,'h',*ht]
                    group.append(encode(h,C))
                    delta = group[-1]-group[0]
                    np.testing.assert_allclose([delta[:12]@delta[:12],delta[12:]@delta[12:]],
                                               score(q,h,W,B),rtol=1.e-9)
                vectors.append(group)
            library_vectors = np.array(vectors)
            for sigma in (.005,.01,.02):
                counts = []
                for ic,c in enumerate('ABCD'):
                    train = library_vectors[np.arange(4)!=ic]
                    q = train[:,0]
                    for iv,variant in enumerate(VARIANTS,1):
                        h = train[:,np.arange(7)!=iv][:,1:].reshape(-1,16)
                        assert h.shape==(15,16) and q.shape==(3,16)
                        for source in (0,iv):
                            values = decisions(library_vectors[ic,source],q,h,noise[ic,source],sigma,source==0)
                            a,b,g,l = map(int,values)
                            assert b-a==g-l and 0<=g+l<=N
                            records.append(dict(rho=rho,mode=mode,sigma=sigma,case=c,omitted=variant,
                                                source='q' if source==0 else variant,n=N,third=a,joint=b,
                                                gained=g,lost=l))
                            counts.append(values)
                m = np.array(counts).reshape(4,6,2,4)/N
                q3,h3 = m[:,:,:,0].mean(axis=(0,1))
                qj,hj = m[:,:,:,1].mean(axis=(0,1))
                gain = (m[:,:,:,1]-m[:,:,:,0]).mean(axis=2)
                summary.append(dict(rho=rho,mode=mode,sigma=sigma,third_q=q3,third_h=h3,
                                    joint_q=qj,joint_h=hj,third=(q3+h3)/2,joint=(qj+hj)/2,
                                    delta=gain.mean(),min_delta=gain.min(),max_delta=gain.max(),
                                    improved=int((gain>0).sum()),worse=int((gain<0).sum())))
    assert len(records)==576 and len(summary)==12
    save(Path('decisions.csv'),records)
    save(Path('summary.csv'),summary)


if __name__=='__main__':
    run()
