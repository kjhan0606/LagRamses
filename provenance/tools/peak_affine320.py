"""Track the growth and alignment of the velocity remaining after one fit."""
import json
from pathlib import Path
import numpy as np
from peak_growth_affine import fit, output, site

ref = json.loads(Path("prior.json").read_text())[0]
assert ref["site"] == site["site"] == "q_PP"
report = {}
for step, epoch, idx in [(160, .011699877790578905, 2), (320, .01387312356273937, 3)]:
    q, n = (output(b, index=i, target=epoch, step=step)[0][1:4].copy()
            for b, i in zip("qn", (idx, idx-1)))
    row, residual = fit(1000*(q-n))
    if step == 160:
        for key in row:
            np.testing.assert_allclose(row[key], ref["late"][key], rtol=1.e-10, atol=1.e-12)
        first = residual
    else:
        coef = np.sum(first*residual)/np.sum(first**2)
        other = residual-coef*first
        power = lambda x: np.sum(x*x)/x.shape[1]/x.shape[2]
        np.testing.assert_allclose(power(residual), coef**2*power(first)+power(other), rtol=1.e-10)
        row.update(fitted_amplitude=coef, residual_time_cosine=coef*np.sqrt(power(first)/power(residual)),
                   orthogonal_rms_ms=np.sqrt(power(other)),
                   orthogonal_power_pct=100*power(other)/power(residual))
    report[step] = dict(a=epoch, z=1/epoch-1, **row)
print(json.dumps(report, indent=2, allow_nan=False))
