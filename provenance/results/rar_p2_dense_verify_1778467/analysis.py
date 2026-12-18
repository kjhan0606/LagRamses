"""Independently verify corrected mock scores at all quadrature sizes."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp


def contrast(total):
    # total axes: quadrature, case, truth prior, truth model, fitted prior, fitted model, mock
    assert total.shape == (4,2,2,2,2,2,768)
    q = logsumexp(total[:,:,:,:,:,0,:], axis=4) - np.log(2)
    h = logsumexp(total[:,:,:,:,:,1,:], axis=4) - np.log(2)
    return q-h


def main():
    old=np.load('old_group_logs.npz')
    new=np.load('new_group_logs.npz')
    assert len(old.files)==5 and set(old.files)==set(new.files)
    maximum=0.0
    for key in old.files:
        np.testing.assert_allclose(old[key],new[key],rtol=0,atol=1e-9)
        maximum=max(maximum,float(np.max(np.abs(old[key]-new[key]))))
    toy=np.zeros((4,2,2,2,2,2,768))
    toy[:,:,:,:,:,1,:]=np.log(3.)
    np.testing.assert_allclose(contrast(toy),-np.log(3.),rtol=0,atol=1e-14)
    np.testing.assert_allclose(contrast(toy[:,:,:,:,:,[1,0],:]),np.log(3.),rtol=0,atol=1e-14)
    with open('scores.csv',newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==192
    count=0
    for skip in ('none',*sorted(new.files)):
        total=sum(new[k] for k in new.files if k!=skip)
        margin=contrast(total)
        for row in rows:
            if row['omitted']!=skip:
                continue
            j=(2,4,8,16).index(int(row['points']))
            c=('original','straight').index(row['case'])
            p=('constant_sfr_broad','broad_formed_mass').index(row['prior'])
            b=('qumond','nfw').index(row['source'])
            v=margin[j,c,p,b]
            assert int(row['draws'])==len(v)
            assert int(row['choose_q'])==np.count_nonzero(v>0)
            np.testing.assert_allclose(float(row['median_log_ratio']),np.median(v),rtol=0,atol=1e-9)
            count+=1
    assert count==192
    Path('verification.json').write_text(json.dumps(dict(group_arrays=len(old.files),max_group_abs_difference=maximum,
        scores_checked=count,selection_counts_and_medians_agree=True,prior_average_test=True,model_swap_test=True,
        no_observed_velocity=True,scope='Code replay on one fixed mock library, not independent scientific validation.'),indent=2)+'\n')


if __name__=='__main__':
    main()
