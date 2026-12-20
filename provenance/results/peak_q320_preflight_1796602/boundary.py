"""Verify the snapshot identity against the segment report at both boundaries."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np


def verify(number,step,report):
    assert (number,step) in (("00002",160),("00003",240),("00004",320))
    parent = json.loads(Path(report).read_text())
    root = Path("output_"+number)
    assert (root/"COMPLETE").read_text().strip()==number
    h5 = root/("data_"+number+".h5")
    assert h5.stat().st_size==parent["checkpoint"]["bytes"]
    assert h5.stat().st_size<32*1024**3
    with h5py.File(h5) as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item()==h["qumond_source_generation"].item()==step
        assert h["qumond_source_mode"].item()==63 and h["qumond_birth_level"].item()==14
        assert h["ncpu"].item()==16 and h["nlevelmax"].item()==14
        np.testing.assert_allclose([h[k].item() for k in ("aexp","time")],
                                   [parent["aexp"],parent["time"]],atol=1.e-11,rtol=0)
    assert parent["checkpoint_step"]==step and parent["max_residual"]<=1.e-9
    assert min(parent["checkpoint"]["minimum"][:2])>0


if __name__=="__main__":
    verify(sys.argv[1],int(sys.argv[2]),sys.argv[3])
