"""Synthetic independent distances on the same m11q test signals."""
from scipy.special import logsumexp
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
import forecast as fc
from mixture import signals
from shape import controls, write

TRUTHS = ("Q", "NFW", "m11q")
SETS = ("frozen", "local")


def main():
    prior = fc.PRIORS[0]
    z = np.load("observed.npz",allow_pickle=False)
    common, orig = signals(z)
    covs, windows = controls(z)
    src, stars, gas, field, response, _, _ = fc.setup()
    donors = fc.halo_inputs()
    draws = np.load("draws.npz", allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    tag = f"candidate{order.index(fc.NAME)}_{prior}_"
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    series, support = fc.forecasts(src,stars,gas,field,response,
           {"m11q":donors["m11q"]},draws,tag,prior,sigma,delta)
    pred = {("Q" if k=="QUMOND" else k):vals[0] for (k,p),vals in series.items() if p}
    for k,p in zip(("Q","NFW"),orig[:2],strict=True):
        np.testing.assert_allclose(pred[k][common],p,rtol=0,atol=1.e-9)
    split = json.loads(Path("split.json").read_text())
    tests = {k:np.array(split[prior+"_"+k]["test"]) for k in SETS}
    refs = {k:np.array(split[prior+"_"+k]["ref"]) for k in SETS}
    test = np.intersect1d(*tests.values())
    assert len(test)>0 and support["m11q"][test].all()
    for r in refs.values():
        assert not np.intersect1d(test,r).size
    with open("scores.csv") as f:
        old = list(csv.DictReader(f))
    distance = draws[tag+"distance_mpc"]
    # The same synthetic independent log-distance error enters both labels.
    # Its normalizing factors cancel because both use identical prior draws.
    previous = json.loads(Path("previous.json").read_text())
    np.testing.assert_array_equal(test, previous["indices"])
    with open("previous.csv") as f:
        old = list(csv.DictReader(f))
    sigmas = (0., .20, .10, .05)
    noise_d = np.random.default_rng(20261224).standard_normal(len(test))
    rows, support_rows, means = [], [], []
    weights = {}
    for key, ref in refs.items():
        for sd in sigmas:
            if sd:
                obs = np.log(distance[test]) + sd*noise_d
                logw = -.5*((obs[:,None]-np.log(distance[ref]))/sd)**2
            else:
                logw = np.zeros((len(test),len(ref)))
            logw -= logsumexp(logw, axis=1)[:,None]
            weights[key,sd] = logw
            ess = 1./np.exp(2*logw).sum(axis=1)
            assert np.all((ess>=1-1.e-8)&(ess<=len(ref)+1.e-8))
            support_rows.append(dict(reference=key,log_error=sd,n=len(ref),min_ess=ess.min(),
                                     p16=np.percentile(ess,16),median_ess=np.median(ess),
                                     below_20=(ess<20).mean(),below_50=(ess<50).mean()))
    # Match the original order of noise assignments, including the sign.
    rng = np.random.default_rng(20261223)
    ix = tests["frozen"]
    subset = np.searchsorted(np.sort(ix), test)
    restore = np.argsort(ix)[subset]
    np.testing.assert_array_equal(ix[restore], test)
    sign = rng.choice([-1.,1.], (len(ix),1))[restore]
    for name, w in windows.items():
        errors = w[rng.permutation(np.arange(len(ix))%len(w))][restore]
        for start in (0,1):
            c = np.mean([a for t,a in covs.items() if t != name],axis=0)
            L = np.linalg.cholesky(c[start:,start:])
            def white(x):
                return np.linalg.solve(L,x[:,start:].T).T
            for truth in TRUTHS:
                y = white(pred[truth][test]*sign + errors)
                for key, ref in refs.items():
                    ll = []
                    for model in ("Q","NFW"):
                        p = white(pred[model][ref])
                        dot = y @ p.T
                        ll.append(np.logaddexp(dot,-dot) - .5*np.sum(p*p,axis=1))
                    for sd in sigmas:
                        a,b = (logsumexp(v+weights[key,sd],axis=1) for v in ll)
                        margin = a-b
                        assert np.isfinite(margin).all()
                        metrics = dict(Q=(margin>0).mean(), strong_Q=(margin>=np.log(10.)).mean(),
                                       strong_NFW=(margin<=-np.log(10.)).mean())
                        if not sd:
                            row, = [r for r in old if r["truth"]==truth and r["field"]==name
                                    and int(r["rings"])==3-start]
                            for m, val in metrics.items():
                                assert val==float(row[key+"_"+m])
                        rows.append(dict(reference=key,log_error=sd,rings=3-start,
                                         truth=truth,field=name, **metrics))
    for key in SETS:
        for sd in sigmas:
            for n in (3,2):
                result = dict(reference=key, log_error=sd,rings=n)
                for truth in TRUTHS:
                    v = [r for r in rows if r["reference"]==key and r["log_error"]==sd
                         and r["rings"]==n and r["truth"]==truth]
                    assert len(v)==3
                    for metric in ("Q","strong_Q","strong_NFW"):
                        result[truth+"_"+metric] = np.mean([r[metric] for r in v])
                means.append(result)
    write("distance.csv", rows)
    write("support.csv", support_rows)
    write("distance_summary.csv",means)


if __name__=="__main__":
    main()
