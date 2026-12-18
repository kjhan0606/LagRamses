"""Separate the matched gravity-law contrast from the two-model difference."""
import json
from pathlib import Path

import numpy as np
from peak_fixed_sites import evaluate


def read(name):
    return json.loads(Path(name).read_text())


source = read("pair/flow.json")
xyz = np.asarray(source["sites"])
assert xyz.shape == (54, 3)
qm, nm = [read(f"{label}/summary.json") for label in ("qumond", "newton")]
for key in ("initial", "aexp", "time_start", "time_final", "min_dt", "steps", "sites_xyz"):
    assert qm[key] == nm[key], key
assert qm["aexp"] == source["a"] or np.isclose(qm["aexp"], source["a"], atol=0, rtol=1e-11)
assert qm["steps"] == 621 and qm["min_dt"] == .0425
assert qm["stars"] == nm["stars"] == qm["sinks"] == nm["sinks"] == 0
_, newton = evaluate("newton", xyz)
q = {k: np.asarray(v) for k, v in source["models"]["qumond"].items()}
l = {k: np.asarray(v) for k, v in source["models"]["lcdm"].items()}
np.testing.assert_array_equal(q["initial_delta"], newton["initial_delta"])
out = {"aexp": qm["aexp"], "sites": xyz.tolist(),
       "scope": "One phase draw. Fixed Eulerian locations selected on the baryon-only initial field.",
       "newton": {key: value.tolist() for key, value in newton.items()}, "contrasts": {}}
for key in ("change", "inward_1_kms", "inward_2_kms", "T_over_mu_K"):
    # This identity is conditional on using the baryon-only background
    # for the middle term. No additive decomposition of the force is assumed.
    qn = q[key] - newton[key]
    nl = newton[key] - l[key]
    ql = q[key] - l[key]
    bound = 8*np.finfo(float).eps*(abs(q[key]) + abs(newton[key]) + abs(l[key]))
    assert np.all(abs(qn + nl - ql) <= bound)
    out["contrasts"][key] = {
        "q_minus_n": qn.tolist(), "n_minus_l": nl.tolist(), "q_minus_l": ql.tolist(),
        "q_minus_n_p10_p50_p90": np.percentile(qn, [10, 50, 90]).tolist(),
        "opposite_q_n_signs": int(np.count_nonzero(q[key]*newton[key] < 0)),
        "opposing_contributions": int(np.count_nonzero(qn*nl < 0)),
        "same_direction_qn_and_ql": int(np.count_nonzero(qn*ql > 0)),
    }
print(json.dumps(out, indent=2, allow_nan=False))
