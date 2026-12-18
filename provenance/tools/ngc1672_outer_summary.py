"""Compare outer contrast under the same halo and gas perturbations across grids."""
import csv
import json
from itertools import product
import numpy as np

rows = {}
w = np.log10([120.,152.,184.])
f = (w[1]-w[0])/(w[2]-w[0])
weights = np.array([f-1,1.,-f])
for job in [1775499,1775501,1775502,1775503]:
    with open(f'{job}.csv') as source:
        for r in csv.DictReader(source):
            k = (r['geometry'],int(r['mesh']),r['case'],float(r['stellar_offset']),float(r['concentration_offset']))
            assert k not in rows
            for field,name in [('b','baryon'),('q','qumond'),('h','nfw')]:
                y = np.array([float(r[f'{field}_{a}_ms2']) for a in [120,152,184]])
                assert np.all(y>0) and abs(weights@np.log10(y)-float(r[name])) < 1e-12
            assert abs(float(r['qumond'])-float(r['nfw'])-float(r['gap'])) < 1e-12
            rows[k] = [float(r[c]) for c in ['qumond','nfw','gap']]
assert len(rows)==315
summary = {}
def span(x):
    return [float(np.min(x)),float(np.max(x))]
for g in ['phangs_geometry','hi_geometry','infrared_geometry']:
    def fields(n):
        return np.array([rows[g,n,c,s,d] for c,s,d in product(
            ['measured','all','120','152','184'],[-.15,0.,.15],[-.11,0.,.11])]).reshape(5,9,3)
    a = fields(384)
    np.testing.assert_allclose(np.ptp(a[:,:,0],axis=1),0)
    summary[g] = dict(base_gap=span(a[0,:,2]),all_gap=span(a[:,:,2]),nominal=a[0,4].tolist(),
        gas_effect=span(a[1:,:,2]-a[0,:,2]),max_grid_change=np.abs(a-fields(256)).max(axis=(0,1)).tolist(),
        q=span(a[:,:,0]),nfw=span(a[:,:,1]))
with open('summary.json','w') as out:
    json.dump(summary,out,indent=2,allow_nan=False)
