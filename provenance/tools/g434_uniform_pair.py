"""Verify that the uniform QUMOND outputs match both zoom epochs."""
import json
from pathlib import Path
import numpy as np

from g434_qumond_parent_target import audit
from g434_matched_density import snapshot_density

report = audit(Path("rank_0.log"), "matched_pair")
report["snapshots"] = []
for i, epoch in enumerate((.01046884562391525, .01151114804179476), 1):
    delta, h = snapshot_density(f"output_{i:05d}/data_{i:05d}.h5")
    np.testing.assert_allclose(h["aexp"], epoch, rtol=1e-11, atol=0)
    np.testing.assert_allclose([h["omega_m"],h["omega_b"],h["boxlen_ini"],h["h0"]],
                               [.0493017,.0493017,25.,67.36], rtol=1e-6)
    assert np.isfinite(delta).all() and delta.min() > -1
    report["snapshots"].append(dict(h, minimum=delta.min(), maximum=delta.max()))
print(json.dumps(report, indent=2, allow_nan=False))
