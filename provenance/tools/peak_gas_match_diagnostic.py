"""Audit gas matching in same-epoch QUMOND and LCDM apertures."""
import json
import numpy as np

rows=np.loadtxt('paired.tsv',ndmin=2)
assert rows.shape==(686,11) and np.isfinite(rows).all()
assert set(rows[:,3])=={8.,16.}
summary=json.load(open('input_summary.json'))
out={'a':summary['a'], 'units':'signed background-subtracted aperture monopoles',
     'criterion':'absolute log10 ratio of positive gas monopoles', 'radii':{}}
for radius in (8,16):
    x=rows[rows[:,3]==radius]
    assert len(x)==343
    lg,qg=x[:,4],x[:,7]
    valid=(lg>0)&(qg>0)
    delta=np.log10(lg[valid]/qg[valid])
    all_positive=(x[:,4:7]>0).all(axis=1)&(x[:,7:10]>0).all(axis=1)
    matched=np.zeros(len(x),dtype=bool)
    matched[all_positive]=np.abs(np.log10(lg[all_positive]/qg[all_positive]))<=.1
    assert int(matched.sum())==summary[str(radius)]['matched']
    np.testing.assert_array_equal(x[:,10].astype(bool),matched)
    counts={str(t):int(np.sum(np.abs(delta)<=t)) for t in (.1,.3,.5,1.)}
    out['radii'][str(radius)]={'radius_kpc':summary[str(radius)]['radius_kpc'],
        'common':len(x),'both_positive':int(valid.sum()),'gas_sign_disagreement':int(np.sum(lg*qg<0)),
        'log10_lcdm_over_qumond_p10_p50_p90':np.percentile(delta,[10,50,90]).tolist(),
        'minimum_abs_log_difference_dex':float(np.abs(delta).min()),'counts_within_dex':counts}
print(json.dumps(out,indent=2,allow_nan=False))
