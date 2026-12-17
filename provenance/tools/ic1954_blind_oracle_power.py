#!/usr/bin/env python3
"""Optimistic, conditional three-ring detection limits from archived predictions.

No observed velocities, cubes, or error bars are read. This is an oracle
simple-pair calculation, not a calibrated pipeline or a sample forecast.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import NormalDist

EXPECTED='6a94c3dd26ca186c375f31d579ce5ff9937665f888e465e0720b0d7fdebc8ee7'
ALPHA=.05
NORMAL=NormalDist()
Z_ALPHA=NORMAL.inv_cdf(1-ALPHA)

def forecast(path):
    raw=path.read_bytes()
    if sha256(raw).hexdigest()!=EXPECTED: raise ValueError('Unexpected prediction archive')
    obj=json.loads(raw)
    if obj['radii_arcsec']!=[40.,72.,104.]: raise ValueError('Unequal or changed ring locations')
    rows=[]
    for candidate in obj['results']:
        if candidate['model']!='dc14' or candidate['calibration']!='offset_and_slope': continue
        if candidate['scope'] not in ('all_sources','fixed_geometry','identical_source'):continue
        q=candidate['q_kms']; h=candidate['halo_kms']
        bend=(q[1]-0.5*(q[0]+q[2]))-(h[1]-0.5*(h[0]+h[2]))
        residual=candidate['closest_feasible_max_residual_kms']
        if abs(abs(bend)-2*residual)>1e-9: raise ValueError('Prediction and bend disagree')
        def power(sigma):
            return 1-NORMAL.cdf(Z_ALPHA-abs(bend)/(math.sqrt(1.5)*sigma))
        required=abs(bend)/(math.sqrt(1.5)*(Z_ALPHA+NORMAL.inv_cdf(.90)))
        rows.append({'scope':candidate['scope'],'geometry':candidate['geometry'],
            'signed_bend_difference_kms':bend,
            'feasible_candidate_half_bend_difference_kms':residual,
            'max_oracle_power_at_alpha_0p05':{str(s):power(s) for s in (.25,.5,1.,2.)},
            'independent_equal_sigma_kms_for_90pct_oracle_power':required,
            'q_source':candidate['qumond_source'],'halo_source':candidate['halo_source']})
    if len(rows)!=6 or len([r for r in rows if r['scope']=='fixed_geometry'])!=4:raise ValueError('Missing cases')
    return {'input_sha256':EXPECTED,'radii_arcsec':obj['radii_arcsec'], 'alpha':ALPHA,
       'test':'oracle one-sided Gaussian, QUMOND versus one feasible DC14 pair, common free offset and slope',
       'assumptions':['no observed velocities read','independent unbiased equal Gaussian errors on three force-equivalent speeds',
          'candidate-specific sign known in advance','exactly one fixed candidate pair','offset and slope unrestricted',
          'no uncertainty in baryons, pressure support, distance, orientation or numerical force'],
       'interpretation':'A feasible halo pair bounds worst-case power from above for its associated QUMOND case. '
          'Positive sampled gaps do not lower-bound model separation. They are not measured errors or calibrated full-cube power.',
       'per_case':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=Path)
    print(json.dumps(forecast(p.parse_args().archive),indent=2,allow_nan=False))
