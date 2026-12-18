"""Initial QUMOND sensitivity to the absolute primordial amplitude on a periodic grid."""
import json
from pathlib import Path
import numpy as np
from peak_reference_ic import field
from peak_uniform_force import forces

norm = np.linalg.norm
a = .01
n = 256
unit = (a*100/.6736*3.08e22)/(a*a*3.08e22/67360)**2
data = {}
out = {}
for name in ("pilot","reference"):
    p = Path(name)
    delta = field(p/"q/ics/level_008/ic_deltab").reshape((n,)*3)
    rhs = 1.5*.0493017*a*(delta-delta.mean())
    gn,gq,en,eq = forces(rhs,1.2e-10/unit)
    assert np.isfinite([en,eq]).all()
    data[name] = gn,gq
    vals = [norm(g)/n**1.5 for g in (gn,gq)]
    if name=="pilot":
        np.testing.assert_allclose(vals,[6.792188516996086e-8,6.229444571430048e-7],rtol=1e-6,atol=0)
    out[name] = dict(newton_rms=vals[0]*unit,qumond_rms=vals[1]*unit,boost=vals[1]/vals[0],
                     poisson_errors=[en,eq])
    del rhs,delta
scales = [json.loads(Path(d,"normalization.json").read_text())["force_pnorm"] for d in ("pilot","reference")]
ratio = np.sqrt(scales[1]/scales[0])
for label,x,y in zip(("newton","qumond"),data["pilot"],data["reference"]):
    alpha = np.vdot(x,y)/np.vdot(x,x)
    out[label] = dict(rms_ratio=norm(y)/norm(x),best_scale=alpha,
                      shape_error=norm(y-alpha*x)/norm(y),linear_error=norm(y-ratio*x)/norm(y),
                      deep_limit_error=norm(y-np.sqrt(ratio)*x)/norm(y))
assert out["newton"]["linear_error"] < 1e-6
print(json.dumps(out,indent=2,allow_nan=False))
