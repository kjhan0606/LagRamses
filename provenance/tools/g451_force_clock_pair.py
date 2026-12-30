"""Separate rank dependence from the force refresh for G451 at step 572."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from g451_force_clock_check import collect, report, rings


def compare(low, high):
    meta = json.loads((low/'geometry.json').read_text())
    assert meta==json.loads((high/'geometry.json').read_text())
    cases = {}
    fields = {}
    for n,src in ((8,low),(32,high)):
        cases[n] = report(src,n,f'rings{n}.csv')
        fields[n] = collect(src,meta,n)
    before,left,dt,keys = fields[8]
    prior,right,step,ids = fields[32]
    np.testing.assert_array_equal(keys,ids)
    np.testing.assert_array_equal(dt,step)
    np.testing.assert_array_equal(before,prior)
    np.testing.assert_array_equal(left[:,3],right[:,3])
    out = dict(step=meta['step'],aexp=meta['a'],before_identical=True,
               per_rank_count=cases,levels={},frames={})
    for lev,ix in meta['samples'].items():
        f8,f32 = left[ix,:3],right[ix,:3]
        dv = (right[ix,4:7]-left[ix,4:7])/left[ix,3,None]
        size = np.linalg.norm(f8)
        assert size>0
        out['levels'][lev] = dict(n=len(ix),rank_change_l2=np.linalg.norm(f32-f8)/size,
            refresh_l2=np.linalg.norm(f8-before[ix,:3])/size,
            max_rank_delta_v_kms=np.linalg.norm(dv,axis=1).max()*meta['vel_kms'])
    paired = []
    for l,r in zip(rings(meta,before,left),rings(meta,before,right),strict=True):
        for key in ('frame','proper_kpc','cell_kpc','distinct_cells','central_hits',
                    'saved_inward_m_s2','saved_vphi_kms','saved_streaming_dominates'):
            assert l[key]==r[key]
        a,b = l['refreshed_inward_m_s2'],r['refreshed_inward_m_s2']
        old = l['saved_inward_m_s2']
        radius = l['proper_kpc']
        paired.append(dict(frame=l['frame'],radius_kpc=radius,distinct=l['distinct_cells'],
                    two_cells=bool(radius>=2*l['cell_kpc'] and l['central_hits']==0),
                    saved_g=old,refreshed8_g=a,refreshed32_g=b,refresh_dex=l['delta_g_dex'],
                    rank_dex=np.log10(b/a) if min(a,b)>0 else None,rank_delta_g=b-a,
                    rank_delta_vc_kms=r['refreshed_vc_kms']-l['refreshed_vc_kms'] if min(a,b)>0 else None,
                    refresh_delta_vphi_kms=l['delta_vphi_kms'],
                    rank_delta_vphi_kms=r['refreshed_vphi_kms']-l['refreshed_vphi_kms'],
                    stream8=l['refreshed_streaming_dominates'],stream32=r['refreshed_streaming_dominates']))
    with open('paired.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(paired[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(paired)
    for name in meta['frames']:
        both = [p for p in paired if p['frame']==name]
        valid = [p for p in both if p['two_cells'] and p['refresh_dex'] is not None and p['rank_dex'] is not None]
        out['frames'][name] = dict(n=len(both),positive_two_cell_radii_kpc=[p['radius_kpc'] for p in valid],
                    max_abs_refresh_dex=max((abs(p['refresh_dex']) for p in valid),default=None),
                    max_abs_rank_dex=max((abs(p['rank_dex']) for p in valid),default=None),
                    max_abs_rank_vc_kms=max((abs(p['rank_delta_vc_kms']) for p in valid),default=None),
                    max_abs_rank_vphi_kms=max(abs(p['rank_delta_vphi_kms']) for p in both),
                    rank_force_sign_changes=sum((p['refreshed8_g']>0)!=(p['refreshed32_g']>0) for p in both),
                    rank_streaming_changes=sum(p['stream8']!=p['stream32'] for p in both))
    return out


if __name__=='__main__':
    assert not sys.flags.optimize
    print(json.dumps(compare(Path(sys.argv[1]),Path(sys.argv[2])),indent=2,allow_nan=False,
                     default=lambda x:x.item()))
