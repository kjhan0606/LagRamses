"""Apply frozen fits from ring-conserving simulations to unrestricted mock emissivity."""
import csv
import sys

import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, ".")
from stress import density, N, PRIORS
from tilt import marginalized

bank = np.load("bank.npz", allow_pickle=False)
sky = np.load("screened.npz", allow_pickle=False)
mix = np.load("mixtures.npz", allow_pickle=False)
old = np.load("original.npz", allow_pickle=False)["lp"]
with open("original.csv") as f:
    baseline = list(csv.DictReader(f))
subsets = {"primary":[1,2,3,4,5,6], "no_J130235":[1,2,3,4,5],
           "centrals":[3,4], "no_pilot":[1,2,3,5,6], "swap":[0,2,3,4,5,6]}
methods = ("map", "interpolate", "mixture")
ring = np.load("conditional.npz", allow_pickle=False)
# Keep both thresholds and all fitted templates independent of the new emissivities.
lp = np.full((7,2,3,4,2,2,2,N//2,2), np.nan)
lp[:,:,:,:2] = old[:,:,:,:2]
for i in range(7):
    print(i, flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    inv = np.linalg.inv(np.linalg.cholesky(C))
    rng = np.random.default_rng(874162+i)
    sign = rng.choice([-1.,1.], size=(N,1))
    noise = rng.normal(size=(N,dim))
    noise = np.tile(noise[N//2:],(2,1))
    sign = np.tile(sign[N//2:],(2,1))
    for p, prior in enumerate(PRIORS):
        key = f"{i}_{prior}"
        assert len(np.unique(bank[key+"_indices"])) == 2*N
        a,b,c,d = [t.reshape(2,2,2*N,dim)@inv.T for t in
                   (bank[key][:2], sky[key], mix[key+"_1"], mix[key+"_8"])]
        fixed = ring[key][1].reshape(2,2,2*N,dim)@inv.T
        obs = np.concatenate([c[:,:,-N//2:], d[:,:,-N//2:]],axis=2)*sign + noise
        for s in (0,1):
            for fit in (0,1):
                part = obs[s]
                x,y = a[fit,:,:N],b[fit,:,:N]
                screen = density(part,y)
                gradient = marginalized(part,.5*(x+y),.5*(y-x),verify=(i==0 and s==fit))
                combined = np.logaddexp(screen,density(part,fixed[fit,:,:N]))-np.log(2.)
                for m, ll in enumerate((screen,gradient,combined)):
                    lp[i,p,m,2,s,fit] = ll[:,:N//2]
                    lp[i,p,m,3,s,fit] = ll[:,N//2:]
assert np.isfinite(lp).all()
rows = []
for sample, ids in subsets.items():
    for p, prior in enumerate(PRIORS):
        for m, method in enumerate(methods):
            joint = lp[ids,p,m].sum(axis=0)
            delta = logsumexp(joint[:,:,0],axis=-1)-logsumexp(joint[:,:,1],axis=-1)
            cut = np.sort(delta[0,1],axis=1)[:,487].max()
            assert np.all((delta[0,1]>cut).mean(axis=1) <= .05)
            refrow, = [v for v in baseline if v["sample"] == sample and v["prior"] == prior
                       and v["method"] == method and v["case"] == "zero"]
            np.testing.assert_allclose(cut, float(refrow["cut"]), atol=1.e-10)
            guard = float(refrow["limit"])
            assert guard >= cut-1.e-10
            for k, iterations in enumerate((0,1,8),1):
                detected = delta[k] > cut
                power, false = detected.mean(axis=2)
                obs = joint[k,0,0]
                reject = np.ones((2,N//2),bool)
                for g in (0,1):
                    ref = np.sort(joint[0,0,0,g,:,g])
                    rank = np.searchsorted(ref, obs[:,:,g], side="right")
                    reject &= (1+rank)/(1+len(ref)) <= .05
                correct = (obs[:,:,0]-obs[:,:,1])*np.array([1.,-1.])[:,None] > 0
                if k == 1:
                    initial = np.stack([*detected, reject])
                changed = np.stack([*detected, reject]) != initial
                # Count paired flips under each label before averaging.
                row = dict(sample=sample, prior=prior, method=method, iterations=iterations,
                           n=N//2, cut=cut, power=power.mean(), false=false.mean(),
                           false_Q=false[0], false_N=false[1], power_Q=power[0], power_N=power[1],
                           reject_both=reject.mean(), gravity_accuracy=correct.mean(),
                           flip_physical=changed[0].mean(), flip_smooth=changed[1].mean(),
                           flip_rejection=changed[2].mean())
                guarded = delta[k] > guard
                row.update(limit=guard,guard_power=guarded[0].mean(),guard_false=guarded[1].mean(),
                           guard_Q=guarded[1,0].mean(),guard_N=guarded[1,1].mean())
                if k == 1:
                    for col in ("cut","power","false","reject_both","gravity_accuracy","guard_power","guard_false","guard_Q","guard_N"):
                        np.testing.assert_allclose(row[col], float(refrow[col]), rtol=0, atol=1.e-8)
                rows.append(row)
assert len(rows) == 90
with open("rates.csv","x",newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
np.savez_compressed("scores.npz", lp=lp)
print("BEAM_FITS_VERIFIED")
