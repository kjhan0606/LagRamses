"""Compare composite accelerations in two baryon-only runs at identical times."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records


def publications(root, model):
    log = (root/"rank_0.log").read_text()
    assert "Run completed" in log
    tags = re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+(-?\d+)", log)
    pubs = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    if len(pubs) < 2 or tags != [(model, "0")] * len(pubs):
        raise ValueError(f"Unexpected gravity mode or record count in {root}")
    assert np.isfinite(pubs).all() and np.all(pubs[:, 9] > 0)
    assert np.max(np.abs(pubs[:, 5:7])) <= 1.e-9
    assert pubs[0, 3] > 0 and (pubs[0, 4] > 0) == (model == "T")
    if model == "F":
        assert np.all(pubs[:, 4] == 0)
    return pubs


def compare(qumond, newton):
    reference = (qumond/"effective.nml").read_text()
    switch = " use_mond=.true."
    assert reference.count(switch) == 1
    assert reference.replace(switch, " use_mond=.false.") == (newton/"effective.nml").read_text()
    q, n = publications(qumond, "T"), publications(newton, "F")
    np.testing.assert_array_equal(q[:, 0], n[:, 0])
    np.testing.assert_allclose(q[:, 1], n[:, 1], rtol=0, atol=1.e-11)
    assert q[0, 2] == n[0, 2] and q[-1, 1] > q[0, 1]
    return dict(qumond=str(qumond.resolve()), newton=str(newton.resolve()),
                scope="Volume-weighted RMS acceleration over the whole AMR domain, in code units",
                records=[dict(step=int(qi[0]), code_time=qi[1], qumond_leaves=int(qi[2]),
                              newton_leaves=int(ni[2]), qumond_rms=qi[9], newton_rms=ni[9],
                              qumond_over_newton=qi[9]/ni[9]) for qi, ni in zip(q, n, strict=True)])


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
