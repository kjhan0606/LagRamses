"""Exploratory two-sided calibration using disjoint straight-control mock surveys."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import binomtest

SEED = 20261219
N = 768
ALPHA_TAIL = 0.025


def summarize(values, low, high):
    n = len(values)
    q = int(np.count_nonzero(values > high))
    h = int(np.count_nonzero(values < low))
    ci = binomtest(q+h, n).proportion_ci(confidence_level=0.95)
    return dict(qumond=q, nfw=h, neither=n-q-h, total=n,
                either_fraction=(q+h)/n,
                nominal_binomial_95_if_iid=[float(ci.low), float(ci.high)])


def main():
    scores = np.load("group_logs.npz")
    assert len(scores.files) == 5
    total = sum(scores[k] for k in scores.files)
    assert total.shape == (4,2,2,2,2,2,N)
    mixed = logsumexp(total, axis=-2) - np.log(2)
    margin = mixed[...,0,:] - mixed[...,1,:]
    assert margin.shape == (4,2,2,2,N) and np.isfinite(margin).all()
    # Split mock survey indices before deriving any threshold. Both input
    # priors and both straight-trend sources contribute to a common bound.
    order = np.random.default_rng(SEED).permutation(N)
    train, test = order[:N//2], order[N//2:]
    assert len(set(train) & set(test)) == 0
    null = margin[3,1,:,:,train]
    assert null.shape == (len(train),2,2)
    threshold_index = math.ceil((len(train)+1)*(1-ALPHA_TAIL))-1
    assert 0 <= threshold_index < len(train)
    upper = max(float(np.sort(null[:,p,b])[threshold_index]) for p in range(2) for b in range(2))
    lower = -max(float(np.sort(-null[:,p,b])[threshold_index]) for p in range(2) for b in range(2))
    assert lower < upper
    entries=[]
    for p,prior in enumerate(("constant_sfr_broad","broad_formed_mass")):
        for b,source in enumerate(("qumond","nfw")):
            for c,case in enumerate(("original","straight")):
                stats = summarize(margin[3,c,p,b,test], lower, upper)
                entries.append(dict(prior=prior, source=source, case=case, **stats))
    out = dict(scope="Exploratory; disjoint survey-index halves from one fixed mock library; no observed velocities.",
               seed=SEED, calibration_surveys_per_scenario=len(train), evaluation_surveys_per_scenario=len(test),
               points_per_reference=16, quantile_order_index_one_based=threshold_index+1,
               nominal_one_tail=ALPHA_TAIL, lower=lower, upper=upper,
               thresholds="most conservative of all four calibration straight controls", scenarios=entries,
               caveat="Thresholds are post hoc; shared mock library and untested physics prevent general coverage claims. Binomial intervals assume independent identically distributed outcomes and do not account for library reuse.")
    Path("calibration.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
