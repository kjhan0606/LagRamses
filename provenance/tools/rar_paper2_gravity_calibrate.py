"""Exploratory gravity-versus-gravity error control on disjoint mock surveys."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

N = 768
SEED = 20261219
ALPHA_TAIL = 0.025


def main():
    logs=np.load('group_logs.npz')
    assert len(logs.files)==5
    total=sum(logs[k] for k in logs.files)
    assert total.shape==(4,2,2,2,2,2,N)
    mix=logsumexp(total,axis=-3)-np.log(2)
    margin=mix[...,0,:]-mix[...,1,:]
    assert margin.shape==(4,2,2,2,N) and np.isfinite(margin).all()
    order=np.random.default_rng(SEED).permutation(N)
    train,test=order[:N//2],order[N//2:]
    assert len(set(train)&set(test))==0
    # A Q choice is an error for NFW or straight mocks; an NFW choice
    # is an error for Q or straight mocks. Enclose both stellar priors.
    a=margin[3]
    q_null=[a[0,p,1,train] for p in range(2)] + [a[1,p,b,train] for p in range(2) for b in range(2)]
    n_null=[a[0,p,0,train] for p in range(2)] + [a[1,p,b,train] for p in range(2) for b in range(2)]
    k=math.ceil((len(train)+1)*(1-ALPHA_TAIL))-1
    assert 0<=k<len(train) and all(x.shape==(len(train),) for x in q_null+n_null)
    upper=max(float(np.sort(x)[k]) for x in q_null)
    lower=-max(float(np.sort(-x)[k]) for x in n_null)
    assert lower<upper
    result=[]
    for c,case in enumerate(('original','straight')):
        for p,prior in enumerate(('constant_sfr_broad','broad_formed_mass')):
            for b,source in enumerate(('qumond','nfw')):
                v=a[c,p,b,test]
                q=int(np.count_nonzero(v>upper)); n=int(np.count_nonzero(v<lower))
                result.append(dict(case=case,prior=prior,source=source,total=len(test),qumond=q,nfw=n,
                                   neither=len(test)-q-n))
    Path('comparison.json').write_text(json.dumps(dict(seed=SEED,calibration_per_scenario=len(train),
        evaluation_per_scenario=len(test),points_per_reference=16,nominal_tail=ALPHA_TAIL,
        upper=upper,lower=lower,order_statistic_one_based=k+1,results=result,
        limitations='Exploratory and post hoc; conditional on one shared model and reference library, not general coverage. Observed velocities remain blind.'),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
