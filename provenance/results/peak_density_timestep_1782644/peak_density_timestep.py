"""Halving the time step at fixed L13 geometry and expansion factor."""
import json
from pathlib import Path

import numpy as np
from peak_density_growth import analyse, snapshot
from peak_density_resolution import seed13, compare

seed = seed13()
ref = json.loads(Path("reference.json").read_text())["8"]["13"]
out = {}
diff = {}
for step in (8,16):
    fields = {}
    for m in "qn":
        a, fields[m] = snapshot(m,1,step,13,m+("13" if step==8 else "half"))
        np.testing.assert_allclose(a,.01007596192292711,rtol=1e-10,atol=0)
    diff[step] = fields["q"]-fields["n"]
    out[step] = analyse({"q":seed},fields)
    if step == 8:
        for count in (32,16,8):
            for method in ("centered","detrended"):
                for m in ("q","n","q_minus_n"):
                    for key,value in out[8][count][method][m].items():
                        np.testing.assert_allclose(value,ref[str(count)][method][m][key],rtol=1e-9,atol=1e-15)
out["full_minus_half_over_half"] = {n:compare(diff[8],diff[16],n) for n in (32,16,8)}
print(json.dumps(out,indent=2,allow_nan=False))
