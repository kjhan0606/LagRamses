"""Read one matched-epoch parent snapshot at preselected Eulerian positions."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

from g434_matched_density import grafic_density, snapshot_density
from g434_qumond_parent_target import audit

branch = sys.argv[1]
if branch == "q":
    report = audit(Path("rank_0.log"),sys.argv[2] if len(sys.argv)>2 else "target")
else:
    assert branch=="l"
    report = json.loads(Path("lcdm_summary.json").read_text())
case = json.loads(Path("selection.json").read_text())["cases"][0]
assert case["seed"]==0 and len(case["sites"])==54
sites = tuple(np.array(case["sites"]).T)
initial,raw = grafic_density(Path("ic8/ic_deltab"))
final,saved = snapshot_density(Path("output_00001/data_00001.h5"))
for key in ("omega_m","omega_b","h0"):
    np.testing.assert_allclose(raw[key],saved[key],rtol=2.e-6)
np.testing.assert_allclose(raw["cell_mpc"]*256*.6736,100.,rtol=2.e-6)
np.testing.assert_allclose(report["aexp"],saved["aexp"],rtol=1.e-10)
if not np.isfinite(final).all() or np.min(final)<=-1:
    raise ValueError("Invalid final gas density")
report["saved"]=saved
report["sites_xyz"]=case["sites"]
for tag,field in (("initial",initial),("final",final)):
    filtered=gaussian_filter(field,1.,mode="wrap")
    report[tag]=dict(contrast=field[sites].tolist(),smoothed=filtered[sites].tolist(),
                     minimum=float(field.min()),maximum=float(field.max()),rms=float(field.std()))
print(json.dumps(report,indent=2,allow_nan=False))
