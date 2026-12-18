"""Isolate the cooling substep limit at fixed integrated proper intervals."""
import json
from pathlib import Path
import sys

import numpy as np
from check_qumond_three_steps import trend, inner
from g434_flux_clock import audit

prior = Path(sys.argv[1])
series = {256:[], 1024:[]}
report = {}
for n in (8,16,32):
    dt = .04/n
    row = report[n] = {}
    for seq in series.values():
        seq.append({})
    for model in ('newtonian','qumond'):
        old = prior/str(n)/model
        new = Path(str(n))/model
        assert (old/'effective.nml').read_text().replace('cooling_varmax=256.', 'cooling_varmax=1024.') == (new/'effective.nml').read_text()
        co, before, eo = audit(old,n,dt)
        ci, after, ei = audit(new,n,dt)
        assert co == ci
        np.testing.assert_array_equal(before[0],after[0])
        if n==8 and model=='newtonian':
            initial = before[0][:,:8]
            w = initial[:,5]**3
        np.testing.assert_array_equal(initial,after[0][:,:8])
        for b,a in zip(before,after):
            np.testing.assert_array_equal(b[:,:6],a[:,:6])
        for k,end in [(256,eo),(1024,ei)]:
            series[k][-1][model] = end['internal_energy']
        shift = ei['internal_energy']-eo['internal_energy']
        row[model+'_shift'] = np.sqrt(inner(w,shift,shift))
    for kind,seq in series.items():
        last = seq[-1]
        last['gap'] = last['qumond']-last['newtonian']
        stats = row[kind] = dict(gap_norm=np.sqrt(inner(w,last['gap'],last['gap'])))
        if len(seq)>1:
            for field in last:
                delta = last[field]-seq[-2][field]
                stats[field+'_change'] = np.sqrt(inner(w,delta,delta))
            stats['relative_change'] = stats['gap_change']/stats['gap_norm']
        if len(seq)>2:
            stats['trends'] = {field:trend(w,*(s[field] for s in seq[-3:])) for field in last}
print(json.dumps(report, indent=2, allow_nan=False))
