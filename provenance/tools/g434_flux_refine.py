"""Track the thermal budget of each gas and of their difference at fixed expansion."""
import json
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import check_case, paired_gap
from check_qumond_three_steps import split, trend

prior = Path(sys.argv[1]) / '1'
data, history, reports = [], [], {}
models = ('newtonian', 'qumond')
for count in (2, 4, 8, 16, 32):
    fields, ledgers = {}, {}
    for model in models:
        path = prior / (model + ('_half' if count == 4 else '')) if count <= 4 else Path(str(count)) / model
        ledger = {}
        info, states, endpoint = check_case(path, count, .04/count, True, True, ledger)
        if not data and not fields:
            initial = states[0][:, :8]
            w = initial[:, 5]**3
            end = info['a'][-1]
        np.testing.assert_array_equal(initial, states[0][:, :8])
        np.testing.assert_allclose(info['a'][-1], end, rtol=1e-12, atol=0)
        np.testing.assert_allclose(sum(ledger.values()), endpoint['internal_energy'], rtol=2e-13, atol=0)
        fields[model] = endpoint
        # The first pre-kick state already includes the first transport sweep.
        ledger['transport'] += ledger.pop('first_pre_kick')
        ledgers[model] = ledger
        reports[f'{count}_{model}'] = dict(a=info['a'][-1], mass_error=info['mass_relative_error'],
                                            clock=info['stellar_clock']['integrated_gyr'])
    for group in fields, ledgers:
        group['gap'] = {k:v-group['newtonian'][k] for k,v in group['qumond'].items()}
    data.append(fields)
    history.append(ledgers)

summary = {}
for i, count in enumerate((4, 8, 16, 32), 1):
    lo, hi = data[i-1:i+1]
    pairs = {k:paired_gap(w,lo['qumond'][k],lo['newtonian'][k],hi['qumond'][k],hi['newtonian'][k])
             for k in hi['gap']}
    budget, order = {}, {}
    for name in hi:
        change = hi[name]['internal_energy'] - lo[name]['internal_energy']
        components = {k:v-history[i-1][name][k] for k,v in history[i][name].items()}
        budget[name] = split(w,change,components)
        if i >= 2:
            order[name] = {k:trend(w,data[i-2][name][k],lo[name][k],v) for k,v in hi[name].items()}
    summary[count] = dict(fields=pairs, budget=budget, trends=order)
print(json.dumps(dict(runs=reports,comparisons=summary), indent=2, allow_nan=False))
