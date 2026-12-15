"""Joint DDO 154 bends with a pressure template and a disjoint-ring NFW calibration."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from ngc2403_external_halo import write_table

root,out = map(Path, sys.argv[1:])
out.mkdir()
def rows(name):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream))

profile = json.loads((root/'ddo154_force_grid_1749741/profile.json').read_text())
archive = rows('ddo154_pressure_projection_1753425/projection.csv')
cases = rows('rar_pilot_transfer_1755792/products/cases.csv')
w = np.array(profile['weights'])
obs = profile['observations']
circ,rot = (np.array(obs[k]['speed_kms']) for k in ('circular','rotation_fixed_cov'))
p = w@(2*np.log10(circ/rot))
assert w.shape==(2,7) and np.linalg.matrix_rank(w)==2 and np.linalg.norm(p)>0
groups = {}
for case in cases:
    if case['galaxy']=='DDO154':
        key = (case['anchor'],float(case['offset']),int(case['guard']),float(case['source'][1:]))
        groups.setdefault(key,[]).append(case)
assert len(groups)==24
results = []
for (anchor,offset,guard,h),pair in groups.items():
    assert [x['pair'] for x in pair]==['1','2'] and pair[0]['dc']==pair[1]['dc']
    base,gap = (np.array([float(x[k]) for x in pair]) for k in ('base_dex','fit_dex'))
    for label,cov in obs['circular']['cov_dex2'].items():
        chol = np.linalg.cholesky(w@np.array(cov)@w.T)
        z,x,y = [np.linalg.solve(chol,v) for v in (p,base,gap)]
        def remove(a):
            return np.linalg.norm(a-z*(a@z)/(z@z))
        ref, = [d for d in archive if d['anchor']==anchor and float(d['stellar_offset'])==offset
                and float(d['c_offset'])==0 and d['covariance']==label and float(d['height'])==h
                and float(d['box'])==64 and float(d['mesh'])==1024]
        np.testing.assert_allclose([np.linalg.norm(x),remove(x)],
                                   [float(ref['joint_distance']),float(ref['retained_distance'])],atol=1e-12,rtol=0)
        # Difference of two model-specific pressure fractions in [0,1].
        shift = np.clip(y@z/(z@z),-1,1)
        limited = np.linalg.norm(y-z*shift)
        assert remove(y)<=limited+1e-12 and limited<=np.linalg.norm(y)+1e-12
        results.append(dict(anchor=anchor,offset=offset,guard=guard,h=h,covariance=label,
                            dc=pair[0]['dc'],base=np.linalg.norm(x),joint=np.linalg.norm(y),
                            shift=shift,bounded=limited,free=remove(y)))
assert len(results)==48
write_table(out/'pressure.csv',results)
write_table(out/'nominal.csv',[x for x in results if x['anchor']=='sparc_m_l_0p5' and x['offset']==0])
summary = []
for label in obs['circular']['cov_dex2']:
    a = [d for d in results if d['covariance']==label]
    for key in ('base','joint','bounded','free'):
        summary.append(dict(covariance=label,metric=key,low=min(d[key] for d in a),high=max(d[key] for d in a)))
write_table(out/'summary.csv',summary)
