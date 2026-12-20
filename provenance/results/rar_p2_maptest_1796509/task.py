"""Blind discrimination under distinct models for the moment-zero response."""
import csv
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, ".")
from stress import density, PRIORS, N
from tilt import marginalized

bank = np.load("bank.npz",allow_pickle=False)
sky = np.load("screened.npz",allow_pickle=False)
methods = ("axisymmetric","gradient","ring","map","interpolate")
cases = ("calibration","axisymmetric","half","map")
subsets = {"primary":[1,2,3,4,5,6],"no_J130235":[1,2,3,4,5],
           "centrals":[3,4],"no_pilot":[1,2,3,5,6],"swap":[0,2,3,4,5,6]}
# target, stellar prior, fitted response, injection, injected structure,
# template structure, injected gravity, survey draw, template gravity
lp = np.zeros((7,2,5,4,2,2,2,N//2,2))
for i in range(7):
    print(i,flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    inv = np.linalg.inv(np.linalg.cholesky(C))
    rng = np.random.default_rng(874162+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))
    z = rng.normal(size=(N//2,1))
    profile = np.repeat(np.linspace(-1.,1.,dim//7),7)*.1
    gain = np.repeat(sky[f"gain{i}"],7)
    for p,prior in enumerate(PRIORS):
        key = f"{i}_{prior}"
        a = bank[key][:2].reshape(2,2,2*N,dim)
        b = sky[key].reshape(2,2,2*N,dim)
        assert np.unique(bank[key+"_indices"]).size==2*N
        x,y = a@inv.T,b@inv.T
        for m,method in enumerate(methods):
            mu,slope = [(x,None),(x,(profile*a)@inv.T),((gain*a)@inv.T,None),
                        (y,None),(.5*(x+y),.5*(y-x))][m]
            cal = mu[:,:,N:N+N//2]
            if slope is not None:
                cal = cal+z*slope[:,:,N:N+N//2]
            test = np.concatenate([cal,x[:,:,-N//2:],.5*(x+y)[:,:,-N//2:],y[:,:,-N//2:]],axis=2)
            e = np.r_[np.arange(N//2),np.tile(np.arange(N//2,N),3)]
            obs = test*sign[e]+noise[e]
            for s in (0,1):
                for fit in (0,1):
                    templates = mu[fit,:,:N]
                    for pair in (0,1):
                        part = obs[s,:,pair*N:(pair+1)*N]
                        if slope is None:
                            ll = density(part,templates)
                        else:
                            ll = marginalized(part,templates,slope[fit,:,:N],i==0 and s==fit)
                        for half in (0,1):
                            lp[i,p,m,2*pair+half,s,fit] = ll[:,half*N//2:(half+1)*N//2]

assert np.isfinite(lp).all()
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
            for k,label in enumerate(cases[1:],1):
                power,false = (delta[k]>cut).mean(axis=2)
                obs = joint[k,0,0]
                reject = np.ones((2,N//2),bool)
                for g in (0,1):
                    ref = np.sort(joint[0,0,0,g,:,g])
                    rank = np.searchsorted(ref,obs[:,:,g],side="right")
                    reject &= (1+rank)/(1+len(ref))<=.05
                correct = (obs[:,:,0]-obs[:,:,1])*np.array([1.,-1.])[:,None]>0
                rows.append(dict(sample=sample,prior=prior,method=method,case=label,n=N//2,
                                 cut=cut,power=power.mean(),false=false.mean(),false_Q=false[0],
                                 false_N=false[1],power_Q=power[0],power_N=power[1],
                                 reject_both=reject.mean(),gravity_accuracy=correct.mean()))
with open("rates.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
np.savez_compressed("scores.npz",lp=lp)
print("MAP_TEST_VERIFIED")
