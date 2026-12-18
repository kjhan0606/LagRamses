"""Evaluate frozen gravity-choice thresholds on fresh mock noise and order."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from rar_paper2_wallaby_fit_dense import score

SEED=20261225


def main():
    source=np.load('library.npz')
    groups={}
    for i in sorted(int(k.split('_')[0]) for k in source.files if k.endswith('_meta')):
        name,group=source[f'{i}_meta']
        fields={k:source[f'{i}_{k}'] for k in ('points','lib','tests','true','lo','hi')}
        groups.setdefault(str(group),[]).append((str(name),fields))
    assert len(groups)==5 and sum(map(len,groups.values()))==6
    baseline=json.loads(Path('frozen.json').read_text())['exploratory_calibration']
    lower,upper=baseline['lower'],baseline['upper']
    assert lower<upper
    score(groups,seed=SEED)
    logs=np.load('group_logs.npz')
    assert set(logs.files)==set(groups)
    total=sum(logs[k] for k in logs.files)
    assert total.shape==(4,2,2,2,2,2,768)
    # Explicitly compare each model after integrating the common prior.
    q=logsumexp(total[:,:,:,:,:,0,:],axis=4)-np.log(2)
    h=logsumexp(total[:,:,:,:,:,1,:],axis=4)-np.log(2)
    margin=(q-h)[3]
    with open('scores.csv',newline='') as stream:
        scores=list(csv.DictReader(stream))
    rows=[]
    for c,case in enumerate(('original','straight')):
        for p,prior in enumerate(('constant_sfr_broad','broad_formed_mass')):
            for b,source_name in enumerate(('qumond','nfw')):
                v=margin[c,p,b]
                match=[r for r in scores if (r['omitted'],r['points'],r['case'],r['prior'],r['source']) ==
                       ('none','16',case,prior,source_name)]
                assert len(match)==1 and int(match[0]['choose_q'])==np.count_nonzero(v>0)
                nq=int(np.count_nonzero(v>upper)); nh=int(np.count_nonzero(v<lower))
                rows.append(dict(case=case,prior=prior,source=source_name,total=len(v),
                                 qumond=nq,nfw=nh,neither=len(v)-nq-nh))
    Path('replicate.json').write_text(json.dumps(dict(seed=SEED,baseline_seed=20261224,
        lower=lower,upper=upper,scenarios=rows,
        scope='Fresh random noise and survey ordering; the same fixed mock signals, references and thresholds.',
        caveat='Not an independent galaxy or model library; no general error-coverage guarantee; observed velocities blind.'),
        indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
