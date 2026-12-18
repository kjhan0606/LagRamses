"""Hold hydro steps, ICs and integrated cooling times fixed across tolerances."""
import json
from pathlib import Path
import sys
import numpy as np
from g434_flux_clock import audit
from check_qumond_three_steps import inner, trend

models = ('newtonian','qumond')
runs = {256:Path(sys.argv[1])/'32',1024:Path(sys.argv[2])/'32',
        2048:Path('2048'),4096:Path('4096')}
fields = {}
for limit,root in runs.items():
    f = fields[limit] = {}
    for model in models:
        path = root/model
        template = (runs[256]/model/'effective.nml').read_text()
        assert (path/'effective.nml').read_text() == template.replace('cooling_varmax=256.',f'cooling_varmax={limit}.')
        log = (path/'run.log').read_text()
        assert float(log.split('Original cooling varmax =')[1].split()[0]) == limit
        clock, states, end = audit(path,32,.00125)
        if limit==256 and model=='newtonian':
            ref_clock = clock
            initial = states[0][:,:8]
            w = initial[:,5]**3
        assert ref_clock == clock
        np.testing.assert_array_equal(initial,states[0][:,:8])
        if limit==256:
            if model=='newtonian':
                baseline = {}
            baseline[model] = states[0]
        np.testing.assert_array_equal(states[0],baseline[model])
        end['specific_energy'] = end['internal_energy']/end['density']
        f[model] = end
    f['gap'] = {k:v-f['newtonian'][k] for k,v in f['qumond'].items()}

def norm(v):
    return np.sqrt(inner(w,v,v))

report = {}
for key in fields[256]['gap']:
    row = report[key] = {}
    for name in (*models,'gap'):
        x = [v[name][key] for v in fields.values()]
        fine = norm(x[-1])
        gap = norm(fields[4096]['gap'][key])
        row[name] = dict(fine_norm=fine,
                         changes=[norm(b-a) for a,b in zip(x,x[1:])],
                         last_relative=norm(x[-1]-x[-2])/fine,
                         last_over_model_gap=norm(x[-1]-x[-2])/gap,
                         from_1024_relative=norm(x[-1]-x[1])/fine,
                         trend=trend(w,*x[-3:]))
print(json.dumps(report,indent=2,allow_nan=False))
