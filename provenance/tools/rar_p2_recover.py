"""Blind equal-odds recovery, with independent library and injection draws."""
import csv
from itertools import product

import numpy as np
from scipy.special import expit, logsumexp

N = 1024
PRIORS = ("constant_sfr_broad","broad_formed_mass")
MODES = ("beam_independent_channels","autocorrelation_hanning")
SCENARIOS = ("physical","smooth","residual")
FEATURES = ("moment","lines","outer")
SAMPLE = {"primary":[1,2,3,4,5,6], "swap":[0,2,3,4,5,6],
          "centrals":[3,4], "no_pilot":[1,2,3,5,6], "without_J124350":[1,2,4,5,6],
          "complete":[1,3,4,6]}


def classify(obs, library):
    # With whitened spectra and equal sign odds, integrate over both
    # senses of rotation. Terms common to both models cancel.
    assert obs.ndim==2 and library.shape==(2,N,obs.shape[1])
    L = []
    for templates in library:
        dot = obs@templates.T
        a = np.abs(dot)
        kernel = a+np.log1p(np.exp(-2*a))-.5*np.sum(templates**2,axis=1)
        L.append(logsumexp(kernel,axis=1))
    return L[0]-L[1]


def validate(obs, library):
    direct = []
    for templates in library:
        t = np.vstack((templates,-templates))
        direct.append(logsumexp(-.5*((obs[:,None,:]-t)**2).sum(axis=2),axis=1))
    target = direct[0]-direct[1]
    np.testing.assert_allclose(classify(obs,library),target,atol=1.e-8)
    np.testing.assert_allclose(classify(-obs,library[::-1]),-target,atol=1.e-8)
    np.testing.assert_allclose(classify(obs,library[[0,0]]),0.,atol=1.e-12)


def measure(scores):
    p = expit(scores)
    hits = .5+.5*np.sign(scores)*np.array([1.,-1.])[:,None]
    balanced = hits.mean(axis=0)
    return dict(accuracy=balanced.mean(),mc_se=balanced.std(ddof=1)/np.sqrt(N),
                recall_Q=hits[0].mean(),recall_N=hits[1].mean(),
                brier=np.mean((p-np.array([1.,0.])[:,None])**2),
                confident_wrong=.5*((p[0]<.05).mean()+(p[1]>.95).mean()))


def main():
    bank = np.load("bank.npz",allow_pickle=False)
    with open("checks.csv") as f:
        info = list(csv.DictReader(f))
    groups = {int(t["index"]):int(t["pgc"]) for t in info}
    assert len(groups)==7 and all(len(set(groups[i] for i in ids))==len(ids)
                                  for ids in SAMPLE.values())
    scores = np.zeros((7,2,2,2,3,3,2,N))
    for i in range(7):
        print(i,flush=True)
        for p in PRIORS:
            ids = bank[f"{i}_{p}_indices"]
            assert len(np.unique(ids))==2*N
            for q in PRIORS:
                assert not np.intersect1d(ids[:N],bank[f"{i}_{q}_indices"][N:]).size
        raw = np.stack([bank[f"{i}_{p}"] for p in PRIORS])
        raw = raw.reshape(2,3,2,2*N,-1)
        dim = raw.shape[-1]
        rng = np.random.default_rng(783301+i)
        sign = rng.choice([-1.,1.],size=(N,1))
        Z = rng.normal(size=(N,dim))
        for m,mode in enumerate(MODES):
            cov = bank[f"{i}_{mode}"]
            noise = Z@np.linalg.cholesky(cov).T
            for f,ix in enumerate((np.arange(0,dim,7),np.arange(dim),np.arange(7,dim))):
                chol = np.linalg.cholesky(cov[np.ix_(ix,ix)])
                inv = np.linalg.solve(chol,np.eye(len(ix)))
                lib = raw[:,:,:,:N,:][...,ix]@inv.T
                hidden = raw[:,:,:,N:,:][...,ix]
                injected = (hidden*sign+noise[:,ix])@inv.T
                validate(injected[0,0,0,:4],lib[0,0])
                for p,s in product(range(2),range(3)):
                    obs = injected[p,s].reshape(2*N,-1)
                    for fit in range(2):
                        llr = classify(obs,lib[fit,s])
                        scores[i,m,p,fit,s,f] = llr.reshape(2,N)
    assert np.isfinite(scores).all()
    rows = []
    for label,ids in list(SAMPLE.items())+[(str(i),[i]) for i in range(7)]:
        joint = scores[ids].sum(axis=0)
        for m,p,fit,s,f in product(range(2),range(2),range(2),range(3),range(3)):
            t = joint[m,p,fit,s,f]
            rows.append(dict(sample=label,mode=MODES[m],truth=PRIORS[p],fit=PRIORS[fit],
                             contrast=SCENARIOS[s],features=FEATURES[f],**measure(t)))
    with open("joint.csv","w",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed("scores.npz",scores=scores)
    print("BLIND_RECOVERY_VERIFIED")


if __name__=="__main__":
    main()
