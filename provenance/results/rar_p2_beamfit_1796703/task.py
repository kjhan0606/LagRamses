"""Test discrimination at fixed observed moment zero and different intrabeam weights."""
import csv
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0,".")
from stress import density, PRIORS, N
from tilt import marginalized

bank = np.load("bank.npz", allow_pickle=False)
sky = np.load("screened.npz", allow_pickle=False)
light = np.load("conditional.npz", allow_pickle=False)
previous = np.load("previous.npz", allow_pickle=False)["lp"]
methods = ("map","interpolate","mixture")
cases = ("calibration","zero","one","four")
subsets = {"primary":[1,2,3,4,5,6], "no_J130235":[1,2,3,4,5],
           "centrals":[3,4], "no_pilot":[1,2,3,5,6], "swap":[0,2,3,4,5,6]}
# Per field, keep label and structure common across the galaxy. In the
# mixture each galaxy draws its own endpoint. The one-update signal is
# excluded from every fit and calibration.
lp = np.full((7,2,3,4,2,2,2,N//2,2), np.nan)
# Conservative alternative: calibrate the mixture fit on both endpoints
# separately in addition to the randomly mixed calibration survey.
ends = np.full((7,2,2,2,2,2,N//2,2),np.nan)
for i in range(7):
    print(i,flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    inv = np.linalg.inv(np.linalg.cholesky(C))
    rng = np.random.default_rng(874162+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))
    z = rng.normal(size=(N//2,1))
    endpoint = rng.integers(2,size=(N//2,1))
    for p,prior in enumerate(PRIORS):
        key = f"{i}_{prior}"
        assert np.unique(bank[key+"_indices"]).size == 2*N
        def whiten(a):
            return a.reshape(2,2,2*N,dim) @ inv.T
        x = whiten(bank[key][:2])
        y = whiten(sky[key])
        one, four = map(whiten, light[key])
        mixture = np.where(endpoint, four[:,:,N:N+N//2], y[:,:,N:N+N//2])
        for m,method in enumerate(methods):
            if m == 0:
                cal = y[:,:,N:N+N//2]
            elif m == 1:
                mu,slope = .5*(x+y),.5*(y-x)
                cal = mu[:,:,N:N+N//2]+z*slope[:,:,N:N+N//2]
            else:
                cal = mixture
            test = np.concatenate([cal,y[:,:,-N//2:],one[:,:,-N//2:],four[:,:,-N//2:]],axis=2)
            e = np.r_[np.arange(N//2),np.tile(np.arange(N//2,N),3)]
            obs = test*sign[e]+noise[e]
            if m == 2:
                obs_end = np.concatenate([y[:,:,N:N+N//2],four[:,:,N:N+N//2]],axis=2)
                obs_end = obs_end*np.tile(sign[:N//2],(2,1))+np.tile(noise[:N//2],(2,1))
            for s in (0,1):
                for fit in (0,1):
                    for pair in range(3 if m == 2 else 2):
                        part = obs_end[s] if pair == 2 else obs[s,:,pair*N:(pair+1)*N]
                        if m == 1:
                            ll = marginalized(part,mu[fit,:,:N],slope[fit,:,:N],i==0 and s==fit)
                        else:
                            ll = density(part,y[fit,:,:N])
                            if m == 2:
                                alt = density(part,four[fit,:,:N])
                                ll = np.logaddexp(ll,alt)-np.log(2.)
                        for half in (0,1):
                            values = ll[:,half*N//2:(half+1)*N//2]
                            if pair == 2:
                                ends[i,p,half,s,fit] = values
                            else:
                                lp[i,p,m,2*pair+half,s,fit] = values
assert np.isfinite(lp).all() and np.isfinite(ends).all()
for k,ref in ((0,0),(1,3)):
    np.testing.assert_allclose(lp[:,:,:2,k],previous[:,:,3:5,ref],rtol=1.e-10,atol=1.e-8)

rows = []
for sample,ids in subsets.items():
    for p,prior in enumerate(PRIORS):
        for m,method in enumerate(methods):
            joint = lp[ids,p,m].sum(axis=0)
            # Equal odds for the two gravity labels applied once per survey.
            delta = logsumexp(joint[:,:,0],axis=-1)-logsumexp(joint[:,:,1],axis=-1)
            # Use the more conservative smooth threshold across both labels.
            cut = np.sort(delta[0,1],axis=1)[:,487].max()
            assert np.all((delta[0,1]>cut).mean(axis=1)<=.05)
            limit = cut
            if method == "mixture":
                z = ends[ids,p].sum(axis=0)
                d = logsumexp(z[:,1,0],axis=-1)-logsumexp(z[:,1,1],axis=-1)
                limit = max(limit,np.sort(d,axis=-1)[:,:,487].max())
                assert np.all((d>limit).mean(axis=-1)<=.05)
            for k,label in enumerate(cases[1:],1):
                detected,spurious = (delta[k]>limit).mean(axis=-1)
                power,false = (delta[k]>cut).mean(axis=2)
                obs = joint[k,0,0]
                reject = np.ones((2,N//2),bool)
                for g in (0,1):
                    ref = np.sort(joint[0,0,0,g,:,g])
                    rank = np.searchsorted(ref,obs[:,:,g],side="right")
                    reject &= (1+rank)/(1+len(ref))<=.05
                correct = (obs[:,:,0]-obs[:,:,1])*np.array([1.,-1.])[:,None]>0
                # Pair the two injected labels within draw. Their noise,
                # rotation signs and many galaxy parameters are shared.
                passed = delta[k]>cut
                base = delta[1]>cut
                def shift(s):
                    d = (passed[s].astype(float)-base[s]).mean(axis=0)
                    return d.mean(),d.std(ddof=1)/np.sqrt(len(d))
                dp,sep = shift(0)
                df,sef = shift(1)
                rows.append(dict(sample=sample,prior=prior,method=method,case=label,n=N//2,
                                 cut=cut,power=power.mean(),false=false.mean(),false_Q=false[0],
                                 false_N=false[1],power_Q=power[0],power_N=power[1],
                                 reject_both=reject.mean(),gravity_accuracy=correct.mean(),
                                 limit=limit,guard_power=detected.mean(),guard_false=spurious.mean(),
                                 guard_Q=spurious[0],guard_N=spurious[1],power_shift=dp,power_shift_se=sep,false_shift=df,false_shift_se=sef))
with open("rates.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
np.savez_compressed("scores.npz",lp=lp,ends=ends)
print("INTRABEAM_TEST_VERIFIED")
