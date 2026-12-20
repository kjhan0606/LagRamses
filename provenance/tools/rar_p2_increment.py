"""Can the full predictions be distinguished from their smooth counterparts?"""
import csv
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0,".")
from stress import N, PRIORS, density

# The null and alternative both mix over the same, survey-wide gravity
# label. The geometry and latent distributions are unchanged.
subsets = {"primary":[1,2,3,4,5,6],"no_pilot":[1,2,3,5,6],
           "centrals":[3,4],"omit_J124350":[1,2,4,5,6]}
cases = ("moment","lines","outer","tilt")
bank = np.load("bank.npz",allow_pickle=False)
original = np.load("scores.npz",allow_pickle=False)["scores"]
# target, stellar prior, case, injected contrast, library contrast,
# injected gravity, draw, library gravity
lp = np.zeros((7,2,4,2,2,2,N,2))
for i in subsets["primary"]:
    print(i,flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    rng = np.random.default_rng(783301+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))@np.linalg.cholesky(C).T
    scale = 1+.1*np.repeat(np.linspace(-1.,1.,dim//7),7)
    for p,prior in enumerate(PRIORS):
        data = bank[f"{i}_{prior}"].reshape(3,2,2*N,-1)
        for k,ix in enumerate((np.arange(0,dim,7),np.arange(dim),np.arange(7,dim),np.arange(dim))):
            inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(ix,ix)]))
            lib = data[:2,:,:N,:][...,ix]@inv.T
            for s in (0,1):
                signal = data[s,:,N:,:]*(scale if k==3 else 1)
                obs = (signal*sign+noise)[...,ix]@inv.T
                for fit in (0,1):
                    ll = density(obs,lib[fit])
                    if s==fit and k<3:
                        np.testing.assert_allclose(ll[...,0]-ll[...,1],original[i,1,p,p,s,k],
                                                   atol=1.e-7,rtol=1.e-8)
                    lp[i,p,k,s,fit] = ll

rows,archive = [],{}
for sample,ids in subsets.items():
    for p,prior in enumerate(PRIORS):
        joint = lp[ids,p].sum(axis=0)
        score = logsumexp(joint,axis=-1)-np.log(2)
        delta = score[:,:,0]-score[:,:,1]
        assert delta.shape==(4,2,2,N) and np.isfinite(delta).all()
        archive[sample+"_"+prior] = delta
        for k,label in enumerate(cases):
            # Calibrate on nominal smooth injections only. Use the higher
            # 95th percentile across the two possible gravity labels.
            ref = delta[1 if k==3 else k,1,:,:N//2]
            order = int(np.ceil((N//2+1)*.95))-1
            threshold = np.sort(ref,axis=1)[:,order].max()
            assert np.all(np.mean(ref>threshold,axis=1)<=.05)
            test = delta[k,:,:,N//2:]
            detect = test>threshold
            power,false = detect.mean(axis=2)
            rows.append(dict(sample=sample,prior=prior,case=label,threshold=threshold,n_per_label=N//2,
                         power=power.mean(),power_Q=power[0],power_N=power[1],false=false.mean(),
                         false_Q=false[0],false_N=false[1],balanced_at_zero=.5*((test[0]>0).mean()+
                         (test[1]<=0).mean()),median_full=np.median(test[0]),median_smooth=np.median(test[1])))
with open("rates.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
np.savez_compressed("statistics.npz",**archive)
print("BLIND_INCREMENT_VERIFIED")
