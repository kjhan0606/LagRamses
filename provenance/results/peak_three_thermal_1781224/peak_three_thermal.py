"""Time refinement of thermal and dense-cell statistics at one matched LCDM epoch."""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from peak_limit_thermal import read,measure,N

fields, steps, masks = [], [], []
for label in ("coarse","half","quarter"):
    src = Path(label)
    info = json.loads((src/"summary.json").read_text())
    assert json.loads((src/"probe.json").read_text())["positive_after_kicks"]
    steps.append(info["steps"])
    gas, meta = read(label)
    if fields:
        np.testing.assert_allclose(meta, reference, rtol=1e-12, atol=0)
    else:
        reference = meta
    fields.append(gas)
    rho = gaussian_filter(gas[:,0].reshape((N,)*3),1.,mode="wrap").ravel()
    masks.append(rho>=np.quantile(rho,.99))
assert steps[:2]==[28,56] and 109<=steps[2]<=115
assert all(m.sum()==167773 for m in masks)
report = dict(steps=steps,a=reference[0])
for name,choose in (("all",slice(None)),("dense",masks[2])):
    a,b,c = [v[choose] for v in fields]
    d,e = [np.abs(y[:,4]-x[:,4]) for x,y in ((a,b),(b,c))]
    report[name] = dict(first=measure(a,b),second=measure(b,c),
                        temperature_change_decreased=int((e<d).sum()),
                        rms_change_K=[np.sqrt(np.mean(v*v)) for v in (d,e)])
report["dense_exits"] = [int((x & ~y).sum()) for x,y in zip(masks,masks[1:])]
i = np.ravel_multi_index((162,80,123),(N,)*3)
report["sensitive_T_over_mu_K"] = [v[i,4] for v in fields]
print(json.dumps(report,indent=2,allow_nan=False))
