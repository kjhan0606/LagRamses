"""Verify the common q_PP stellar tables and the two distinct restart policies."""
import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np


def read(name):
    return json.loads(Path(name + ".json").read_text())


def digest(values):
    return hashlib.sha256(values.astype("<f8", copy=False).tobytes()).hexdigest()


def source(values, branch, ref):
    # phase0_source_identity appends restart metadata after the full Pop III table.
    common = ref["l"]["length"]
    start = ref["q"]["length"]
    assert common - start == 1593
    assert values.ndim == 1 and np.isfinite(values).all()
    assert digest(values[:start]) == ref["q"]["digest"]
    np.testing.assert_array_equal(values[start:start+7], [14, 2, 120, 7, 7, 120, 12])
    assert digest(values[:common]) == ref["l"]["digest"]
    policy = [15, 1] if branch == "q" else [
        16, 1, 8, 8, 22, 1, 18, 22, .5, .5, 3.83573328362753845e-13, 1, .15, 1, 0, 1, 1, 1, 1, 1
    ]
    np.testing.assert_array_equal(values[common:], policy)
    return dict(shared_count=common, shared_digest=digest(values[:common]),
                primordial_count=common-start, primordial_digest=digest(values[start:common]),
                restart_policy=values[common:].tolist())


def check(branch, segment=False, later=False):
    assert branch in ("q", "l")
    summary = read("summary")
    ref = read("reference")
    num = "00003" if later else "00002" if segment else "00001"
    target = .01387312356273937 if later else .011699877790578905 if segment else ref[branch]["epoch"]
    with h5py.File(f"output_{num}/data_{num}.h5") as f:
        h = f["header"].attrs
        assert h["nlevelmax"].item() == h["rar_early_gas_level"].item() == 22
        assert h["rar_early_gas_cut"].item() == .5
        assert f["sinks"].attrs["nsink"].item() == 0
        p = f["particles"]
        assert p.attrs["stellar_source_model_enabled"].item() == 1
        record = source(p["stellar_source_model_values"][:], branch, ref)
        epoch = h["aexp"].item()
        np.testing.assert_allclose(epoch, target, rtol=1e-11, atol=0)
        step = h["nstep_coarse"].item()
        n = p["identity"].size if "identity" in p else 0
        assert n == ref[branch]["particles"]
        if "birth_time" in p:
            for first in range(0, p["birth_time"].size, 500000):
                assert not np.any(p["birth_time"][first:first+500000])
        if branch == "q":
            assert step == summary["checkpoint_step"] == (320 if later else 160 if segment else 8)
            assert h["qumond_source_mode"].item() == 127
            for kind in ("particle", "sink"):
                assert h[f"qumond_{kind}_cloud_width"].item() == 2.**-21
        else:
            assert step == summary["steps"] and n == summary["total_cdm"]
        if branch=="l" and not segment:
            partner = read("partner")
            assert partner["model"] == "q"
            np.testing.assert_allclose(epoch, partner["epoch"], rtol=1e-11, atol=0)
            for key in ("shared_count", "shared_digest", "primordial_count", "primordial_digest"):
                assert record[key] == partner[key]
            record["paired_epoch_difference"] = epoch - partner["epoch"]
        record.update(epoch=epoch, model=branch, step=step, particles=n, sinks=0,
                      early_gas_level=22, early_gas_cut=.5)
        return record


if __name__ == "__main__":
    assert sys.argv[2:] in ([], ["160"], ["320"])
    print(json.dumps(check(sys.argv[1], len(sys.argv)==3, sys.argv[2:]==["320"]), indent=2, allow_nan=False))
