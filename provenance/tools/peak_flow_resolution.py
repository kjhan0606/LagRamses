"""Measure time-step sensitivity at fixed Eulerian sites in the LCDM parent."""
import json
from pathlib import Path

import numpy as np

from peak_fixed_sites import evaluate


def read(path):
    return json.loads(Path(path).read_text())


def measure():
    thermal = read("thermal/comparison.json")
    xyz = np.asarray(thermal["sites"])
    assert xyz.shape == (54, 3) and len(np.unique(xyz, axis=0)) == 54
    assert thermal["candidate"] == 1780374 and thermal["half_step_vs_candidate"]["job"] == 1780511
    meta, coarse = evaluate("lcdm", xyz)
    other, fine = evaluate("fine", xyz, model="lcdm")
    np.testing.assert_allclose(meta, other, rtol=1e-12, atol=0)
    np.testing.assert_array_equal(coarse["initial_delta"], fine["initial_delta"])
    for key, values in (("candidate", coarse), ("fine", fine)):
        np.testing.assert_allclose(values["T_over_mu_K"], thermal[key + "_T_over_mu_K"], rtol=1e-12, atol=0)
    steps = [read(f"{label}/summary.json")["steps"] for label in ("lcdm", "fine")]
    assert steps[0] == 28 and steps[1] > steps[0]
    out = dict(sites=xyz.tolist(), a=meta[0], steps=steps, fields={})
    for key in ("change", "inward_1_kms", "inward_2_kms", "T_over_mu_K"):
        c, f = coarse[key], fine[key]
        diff = abs(f-c)
        out["fields"][key] = dict(coarse=c.tolist(), fine=f.tolist(),
                                  opposite_signs=np.flatnonzero(c*f < 0).tolist(),
                                  abs_shift_p50_p90_max=np.percentile(diff, [50, 90, 100]).tolist(),
                                  max_shift_site=xyz[diff.argmax()].tolist())
    return out


def compare():
    flow = read("resolution/measured.json")
    pair = read("pair/flow.json")
    assert pair["sites"] == flow["sites"] and pair["a"] == flow["a"]
    out = dict(sites=flow["sites"], a=flow["a"], fields={},
               scope="Only LCDM time resolution varied. No bound on QUMOND errors or spatial resolution.")
    for key, values in flow["fields"].items():
        c, f = np.asarray(values["coarse"]), np.asarray(values["fine"])
        np.testing.assert_array_equal(c, pair["models"]["lcdm"][key])
        q = np.asarray(pair["models"]["qumond"][key])
        assert q.shape == c.shape == f.shape == (54,) and np.isfinite(q).all()
        before, after = q-c, q-f
        same = np.sign(before) == np.sign(after)
        above = np.minimum(abs(before), abs(after)) > abs(f-c)
        out["fields"][key] = dict(q_minus_coarse=before.tolist(), q_minus_fine=after.tolist(),
                                  changed_order=np.flatnonzero(~same).tolist(),
                                  both_exceed_lcdm_shift=int(above.sum()),
                                  sensitive_indices=np.flatnonzero(~(same & above)).tolist())
    return out


if __name__ == "__main__":
    import sys

    print(json.dumps({"measure": measure, "compare": compare}[sys.argv[1]](), indent=2, allow_nan=False))
