"""Simultaneous, paired limits on sensitivity to H I profiles within the beam."""
import csv
from itertools import product

import numpy as np

def write(path,rows):
    with open(path+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def contrast(a):
    # Common gravity across fields. Marginalize after summing all six log densities.
    v = np.logaddexp(a[...,0],a[...,1])
    return v[...,0,:,:]-v[...,1,:,:]

def survey(fields,options):
    keys = np.array(list(product(options,repeat=6)))
    out = np.empty((len(keys),2,2,1024))
    for j in range(0,len(keys),32):
        k = keys[j:j+32]
        out[j:j+len(k)] = contrast(fields[np.arange(6),k].sum(axis=1))
    for p in options:
        idx, = np.flatnonzero((keys==p).all(axis=1))
        np.testing.assert_allclose(out[idx],contrast(fields[:,p].sum(axis=0)),atol=1.e-10)
    return out

def quantile(a):
    # 488th order statistic, 1-based, for n=512 calibration surveys.
    return np.partition(a,487,axis=-1)[...,487]

def interval(a):
    return np.quantile(a,[.025,.975])

lp = np.load("family.npz",allow_pickle=False)["lp"]
assert lp.shape == (6,2,2,5,2,2,2,1024,2) and np.isfinite(lp).all()
with open("held.csv") as f:
    old = list(csv.DictReader(f))
priors = ("constant_sfr_broad","broad_formed_mass")
cal,ev = np.random.default_rng(2026122115).integers(512,size=(2,2000,512))
rows, thresholds, bands, shifts = [], [], [], []
for p,prior in enumerate(priors):
    bootstrap = {}
    for m,fit in enumerate(("two","three")):
        fields = lp[:,p,m]
        # 0 radial, 1 annular four, 2 unrestricted eight. 3,4 are the two
        # intermediate one-step variants. They never determine a threshold.
        v = survey(fields,(0,1,2))
        assert len(v)==729
        middle = survey(fields,(3,4))
        assert len(middle)==64
        base = [r for r in old if r["sample"]=="primary" and r["method"]=="mixture"
                and r["prior"]==prior and r["iterations"]=="8"]
        ref, = base
        paired = v[-1,:,:,512:] > float(ref["limit"])
        if m==0:
            assert paired[0].mean()==float(ref["guard_power"])
            assert paired[1,1].mean()==float(ref["guard_N"])
            assert paired[1,0].mean()==float(ref["guard_Q"])
        null = v[:,1,:,:512]
        envelope = null.max(axis=0)
        cuts = dict(fixed=quantile(null).max(), simultaneous=quantile(envelope).max())
        assert cuts["simultaneous"]>=cuts["fixed"]
        for method,cut in cuts.items():
            assert ((null>cut).mean(axis=-1)<=.05).all()
            if method=="simultaneous":
                assert ((envelope>cut).mean(axis=-1)<=.05).all()
            thresholds.append(dict(prior=prior,fit=fit,calibration=method,cut=cut,
                              max_per_assignment=(null>cut).mean(axis=-1).max(),
                              max_any_assignment=(envelope>cut).mean(axis=-1).max()))
        if m==0:
            cuts["previous"] = float(ref["limit"])
        resampled = quantile(envelope[:,cal]).max(axis=0)
        for label,arr in (("endpoints",v),("intermediate",middle)):
            test = arr[:,:,:,512:]
            for g,gravity in enumerate(("Q","NFW")):
                worst = (test[:,1,g].max(axis=0),test[:,0,g].min(axis=0))
                for method,cut in cuts.items():
                    power,false = (test[:,:,g]>cut).mean(axis=-1).T
                    anyfalse,allpower = [(x>cut).mean() for x in worst]
                    assert anyfalse>=false.max() and allpower<=power.min()
                    rows.append(dict(prior=prior,fit=fit,calibration=method,profiles=label,
                                     gravity=gravity,n=len(test),cut=cut,max_false=false.max(),
                                     any_false=anyfalse,mean_false=false.mean(),min_power=power.min(),
                                     all_power=allpower,mean_power=power.mean(),
                                     false_first=false[0],false_last=false[-1],
                                     power_first=power[0],power_last=power[-1]))
                for quantity,x in zip(("any_false","all_power"),worst,strict=True):
                    rate = (x[ev]>resampled[:,None]).mean(axis=1)
                    central = (x>cuts["simultaneous"]).mean()
                    lo,hi = interval(rate)
                    bands.append(dict(prior=prior,fit=fit,profiles=label,gravity=gravity,
                                      quantity=quantity,rate=central,low=lo,high=hi))
                    key = label,gravity,quantity
                    if m==0:
                        bootstrap[key] = central,rate
                    else:
                        c,b = bootstrap[key]
                        dl,dh = interval(rate-b)
                        shifts.append(dict(prior=prior,profiles=label,gravity=gravity,
                                          quantity=quantity,change=central-c,low=dl,high=dh))
assert len(rows)==40 and len(bands)==32 and len(shifts)==16
write("rates",rows)
write("cuts",thresholds)
write("bands",bands)
write("change",shifts)
print("HI_BOUNDS_VERIFIED")

def physical(fields,options,truth=0):
    # Log predictive density of physical or smooth injections fitted with each physical law.
    keys = np.array(list(product(options,repeat=6)))
    out = np.empty((len(keys),2,1024,2))
    for j in range(0,len(keys),32):
        k = keys[j:j+32]
        out[j:j+len(k)] = fields[np.arange(6),k,truth,0].sum(axis=1)
    for k in options:
        idx, = np.flatnonzero((keys==k).all(axis=1))
        np.testing.assert_allclose(out[idx],fields[:,k,truth,0].sum(axis=0),atol=1.e-10)
    return out

results, pairs = [], {}
for p,prior in enumerate(priors):
    for m,fit in enumerate(("two","three")):
        fields = lp[:,p,m]
        v = physical(fields,(0,1,2))
        # One-sided conformal rank for the least probable profile assignment in
        # each survey, under that survey's true physical model. A shared reference
        # within each gravity label is used for every tested emissivity assignment.
        reference = np.sort(np.stack([v[:,g,:512,g].min(axis=0) for g in (0,1)]))
        for truth,curve in enumerate(("physical","smooth")):
            sample = v if truth==0 else physical(fields,(0,1,2),truth)
            for label,y in (("endpoints",sample),("intermediate",physical(fields,(3,4),truth))):
                for g,gravity in enumerate(("Q","NFW")):
                    x = y[:,g,512:]
                    reject = [(1+np.searchsorted(reference[k],x[:,:,k],side="right"))/513 <= .05
                              for k in (0,1)]
                    strong = x[:,:,g]-x[:,:,1-g]>=np.log(10.)
                    full = strong & ~reject[g] & reject[1-g]
                    both = reject[0] & reject[1]
                    assert not (full & both).any()
                    key = p,m,label,g
                    yes = full.all(axis=0)
                    if not truth:
                        pairs[key] = yes
                    original = pairs[key]
                    results.append(dict(prior=prior,fit=fit,curve=curve,profiles=label,gravity=gravity,
                                        all_strong=strong.all(axis=0).mean(),
                                        all_supported=yes.mean(),
                                        lost_from_physical=(original & ~yes).sum(),
                                        gained_from_physical=(yes & ~original).sum(),
                                        any_both_failed=both.any(axis=0).mean(),
                                        any_true_failed=reject[g].any(axis=0).mean(),
                                        any_wrong_supported=((~reject[1-g]) & reject[g] &
                                           (x[:,:,1-g]-x[:,:,g]>=np.log(10.))).any(axis=0).mean()))
assert len(results)==32
write("gravity",results)
print("HI_GRAVITY_VERIFIED")
