"""Integrate a radial brightness error analytically for each target and template."""
import csv
import sys
import numpy as np
from scipy.special import logsumexp

sys.path.insert(0,".")
from stress import N, PRIORS, density


def marginalized(obs, lib, slope, verify=False):
    # Unit covariance after whitening. The prior standard deviation is
    # absorbed in slope. Sign reversal leaves its outer product unchanged.
    y = obs.reshape(-1,obs.shape[-1])
    norms = np.sum(y*y,axis=-1)
    result = []
    for t,w in zip(lib,slope,strict=True):
        d = 1+np.sum(w*w,axis=1)
        power = .5*(norms[:,None]+np.sum(t*t,axis=1)+np.log(d))
        cross = y@t.T
        a = y@w.T
        b = np.sum(t*w,axis=1)
        terms = []
        for sign in (1,-1):
            z = sign*cross-power+.5*(a-sign*b)**2/d
            if verify:
                for j in (0,17,301):
                    cov = np.eye(y.shape[1])+np.outer(w[j],w[j])
                    r = y[:3]-sign*t[j]
                    ref = -.5*(np.linalg.slogdet(cov)[1]+np.sum(r*np.linalg.solve(cov,r.T).T,axis=1))
                    np.testing.assert_allclose(z[:3,j],ref,atol=1.e-7)
            terms.append(logsumexp(z,axis=1))
        result.append(np.logaddexp(*terms)-np.log(2*N))
    return np.stack(result,axis=-1).reshape(2,N,2)


bank = np.load("bank.npz",allow_pickle=False)
ids = [1,2,3,4,5,6]
# Test both signs and a random draw, including a matched fixed-template
# reference under the same new noise draws. One tilt per field per draw.
cases = ("flat","positive","negative","random")
lp = np.zeros((7,2,2,4,2,2,2,N,2))
for i in ids:
    print(i,flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    rng = np.random.default_rng(120793+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))
    inv = np.linalg.inv(np.linalg.cholesky(C))
    x = np.repeat(np.linspace(-1.,1.,dim//7),7)
    random = rng.normal(0.,.1,size=(N,1))
    for p,prior in enumerate(PRIORS):
        data = bank[f"{i}_{prior}"].reshape(3,2,2*N,-1)
        lib = data[:2,:,:N]@inv.T
        w = (.10*x*data[:2,:,:N])@inv.T
        for k,alpha in enumerate((0.,.1,-.1,random)):
            for s in (0,1):
                obs = ((1+alpha*x)*data[s,:,N:]*sign)@inv.T + noise
                for fit in (0,1):
                    lp[i,p,0,k,s,fit] = density(obs,lib[fit])
                    lp[i,p,1,k,s,fit] = marginalized(obs,lib[fit],w[fit],k==0 and s==fit)

rows,archive = [],{}
for label,fields in (("primary",ids),("no_pilot",[1,2,3,5,6]),("centrals",[3,4])):
    for p,prior in enumerate(PRIORS):
        for method in (0,1):
            z = logsumexp(lp[fields,p,method].sum(axis=0),axis=-1)
            delta = z[:,:,0]-z[:,:,1]
            assert delta.shape==(4,2,2,N) and np.isfinite(delta).all()
            archive[f"{label}_{prior}_{method}"] = delta
            for calibration in (0,3):
                ref = delta[calibration,1,:,:N//2]
                order = int(np.ceil((N//2+1)*.95))-1
                threshold = np.sort(ref,axis=1)[:,order].max()
                assert np.all(np.mean(ref>threshold,axis=1)<=.05)
                for k,case in enumerate(cases):
                    reject = delta[k,:,:,N//2:]>threshold
                    power,false = reject.mean(axis=2)
                    rows.append(dict(sample=label,prior=prior,marginal=method,calibration=cases[calibration],
                              case=case,n=512,threshold=threshold,power=power.mean(),false=false.mean(),
                              power_Q=power[0],power_N=power[1],false_Q=false[0],false_N=false[1]))
with open("rates.csv","w",newline="") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
np.savez_compressed("statistics.npz",**archive)
print("TILT_MARGINAL_VERIFIED")
