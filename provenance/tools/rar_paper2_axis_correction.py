"""Audit stellar-prior and gravity axes and recompute blinded mock outcomes."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

N=768


def reduce_prior(total):
    # Axes: quadrature, case, truth prior, truth model, fit prior, fit model, survey.
    assert total.shape==(4,2,2,2,2,2,N)
    joint=logsumexp(total,axis=4)-np.log(2)
    return joint[...,0,:]-joint[...,1,:]


def main():
    # Synthetic labeled axes: equal priors and a factor 3 between models.
    toy=np.zeros((4,2,2,2,2,2,N))
    toy[:,:,:,:,:,1,:]=np.log(3)
    np.testing.assert_allclose(reduce_prior(toy),-np.log(3),atol=1e-14)
    np.testing.assert_allclose(logsumexp(toy,axis=5)[...,0,:]-logsumexp(toy,axis=5)[...,1,:],0,atol=0)
    logs=np.load('group_logs.npz')
    assert len(logs.files)==5
    total=sum(logs[k] for k in logs.files)
    correct=reduce_prior(total)
    # Independent reduction, explicitly slicing each model first.
    q=logsumexp(total[:,:,:,:,:,0,:],axis=4)-np.log(2)
    h=logsumexp(total[:,:,:,:,:,1,:],axis=4)-np.log(2)
    np.testing.assert_allclose(correct,q-h,atol=1e-12,rtol=0)
    old=logsumexp(total,axis=5)-np.log(2)
    old=old[...,0,:]-old[...,1,:]
    with open('old_scores.csv',newline='') as f:
        oldrows=list(csv.DictReader(f))
    results=[]
    priors=('constant_sfr_broad','broad_formed_mass')
    models=('qumond','nfw')
    for c,case in enumerate(('original','straight')):
        for p,prior in enumerate(priors):
            for b,source in enumerate(models):
                v=correct[:,c,p,b,:]
                qcounts=[int(np.count_nonzero(v[k]>0)) for k in range(4)]
                for k,points in enumerate((2,4,8,16)):
                    matches=[r for r in oldrows if (r['omitted'],int(r['points']),r['case'],r['prior'],r['source'])==('none',points,case,prior,source)]
                    assert len(matches)==1
                    assert int(matches[0]['choose_q'])==np.count_nonzero(old[k,c,p,b]>0)
                results.append(dict(case=case,prior=prior,source=source,draws=N,choose_qumond=qcounts,
                    changed_4_to_8=int(np.count_nonzero((v[1]>0)!=(v[2]>0))),
                    changed_8_to_16=int(np.count_nonzero((v[2]>0)!=(v[3]>0)))))
    a=correct[3]
    order=np.random.default_rng(20261219).permutation(N)
    train,test=order[:384],order[384:]
    k=math.ceil((len(train)+1)*.975)-1
    q_null=[a[0,p,1,train] for p in range(2)]+[a[1,p,b,train] for p in range(2) for b in range(2)]
    n_null=[a[0,p,0,train] for p in range(2)]+[a[1,p,b,train] for p in range(2) for b in range(2)]
    upper=max(float(np.sort(x)[k]) for x in q_null)
    lower=-max(float(np.sort(-x)[k]) for x in n_null)
    assert lower<upper
    calibrated=[]
    for c,case in enumerate(('original','straight')):
        for p,prior in enumerate(priors):
            for b,source in enumerate(models):
                v=a[c,p,b,test]
                nq=int(np.count_nonzero(v>upper)); nh=int(np.count_nonzero(v<lower))
                calibrated.append(dict(case=case,prior=prior,source=source,total=len(test),qumond=nq,nfw=nh,
                                       neither=len(test)-nq-nh))
    out=dict(axis_order=['integration','case','truth_prior','truth_model','fit_prior','fit_model','survey'],
        original_bug='Summed fit_model (axis 5) and compared fit_prior; model selections invalid.',
        independent_reduction_verified=True,old_none_counts_reproduced=True,conditional_scores=results,
        exploratory_calibration=dict(seed=20261219,n_calibration=384,n_evaluation=384,lower=lower,upper=upper,
                                     outcomes=calibrated),
        limitations='Same conditional shared mock library and previously selected procedure; no observed velocities; no general coverage claim.')
    Path('corrected.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
