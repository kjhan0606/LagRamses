"""Can local rescaling reproduce the QUMOND differential acceleration vector?"""
import csv
import json
from pathlib import Path
import numpy as np


def residual(cosine):
    # Best nonnegative scalar for Q ~ alpha L is max(0, Q.L / L.L).
    assert np.max(np.abs(cosine)) <= 1+1e-12
    return np.sqrt(1-np.clip(cosine,0,1)**2)


def quantiles(x):
    return np.percentile(x,[10,50,90]).tolist()


def verify():
    x = np.array([2.,0.,0.])
    for y in (np.array([3.,0.,0.]),np.array([3.,4.,0.]),-x):
        c = y@x/(np.linalg.norm(x)*np.linalg.norm(y))
        fit = max(0,y@x/(x@x))*x
        np.testing.assert_allclose(residual(c),np.linalg.norm(y-fit)/np.linalg.norm(y))


verify()
sites = dict(np.load('sites.npz',allow_pickle=False))
pilots = list(csv.DictReader(open('pilot.tsv'),delimiter='\t'))
sites['pilot'] = np.array([[int(row['i'+k]) for k in 'xyz'] for row in pilots])
summary = {}
for name,positions in sites.items():
    assert positions.shape[1]==3 and np.all((positions>=0)&(positions<256))
    blocks = np.ravel_multi_index((positions.astype(int)//64).T,(4,4,4))
    records = {}
    for gas,ratio_col,cos_col in [('l',1,3),('q',2,4)]:
        results = {}
        for radius in (2,4):
            a,b = (np.load(Path(d)/f'{name}_{radius}.npy',allow_pickle=False) for d in ('baseline','coarse'))
            assert a.shape==b.shape==(len(positions),10)
            x,y = a[:,ratio_col],b[:,ratio_col]
            assert min(x)>0 and min(y)>0
            err = residual(a[:,cos_col])
            if radius==2:
                inner_ratio = x
            result = dict(ratio=quantiles(x), residual=quantiles(err),
                          ratio_above_one=int((x>1).sum()), count=len(x),
                          step_abs_dex=quantiles(abs(np.log10(y/x))),
                          step_abs_residual=quantiles(abs(residual(b[:,cos_col])-err)))
            if radius==4:
                result['outer_over_inner'] = quantiles(x/inner_ratio)
            if name=='random':
                assert len(np.unique(blocks))==64
                medians = [np.median(x[blocks==k]) for k in range(64)]
                result.update(block_medians=quantiles(medians),block_range=[min(medians),max(medians)])
            if name=='pilot':
                result['targets'] = {p['sample_signs']:dict(ratio=v,residual=e) for p,v,e in zip(pilots,x,err)}
            results[radius]=result
        records[gas]=results
    summary[name]=records
print(json.dumps(summary,allow_nan=False,indent=2))
