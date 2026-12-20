"""Validate one periodic Group 434 checkpoint and its pre-transport history."""
import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np

root = Path.cwd()
sys.path.insert(0, str(root))
from check import inspect, write
from g434_verified_epoch import epoch

summary = json.loads((root / "summary.json").read_text())
assert summary["completed_steps"] == 8 and summary["final_coarse_step"] == 284
assert (root / "rank_0.log").read_text().count("HDF5 output: output_00007/data_00007.h5") == 1
dump = root / "output_00007/data_00007.h5"
assert 0 < dump.stat().st_size < 24 * 1024**3
with h5py.File(dump) as f, h5py.File(root / "output_00006/data_00006.h5") as prev:
    h = f["header"].attrs
    old = prev["header"].attrs
    for key in ("ncpu ndim boxlen h0 omega_m omega_l omega_b levelmin nlevelmax qumond_sync_schema "
                "qumond_source_mode qumond_force_enabled qumond_mond_type qumond_mu_type "
                "qumond_accelerations qumond_gas_only qumond_initial_particle_level").split():
        np.testing.assert_array_equal(h[key], old[key])
    for key in ("dtold", "dtnew"):
        assert np.isfinite(h[key]).all() and np.all(h[key] >= 0)
    assert h["qumond_proper_time"].item() > old["qumond_proper_time"].item()
    meta = dict(step=h["nstep_coarse"].item(), aexp=h["aexp"].item(),
                time=h["time"].item(), proper_time=h["qumond_proper_time"].item(),
                bytes=dump.stat().st_size)

step, time, _, count = summary["regrids"][3]
assert step == 279 and meta["step"] == 280 and abs(time - meta["time"]) < 1.e-11
scale = json.loads((root / "minmod.json").read_text())["final_scale_factor"]
saved = epoch(root, 7, 280, scale, (root / "checkpoint.sha256").read_text())
# Keep the starting reference untouched. inspect writes its own reference.json.
os.chdir(root / "split")
write("candidate.json", meta)
state = inspect(dump, root, 7)
assert state["final_leaves"] == count and state["min_eint"] > 0
# This segment began at 276. The older helper counts from step 195.
state["completed_steps"] = meta["step"] - 276
state["checkpoint_sha256"] = saved["sha256"]
state["scope"] = "Diagnostic restart only, compare with steps 280 through 283."
write("reference.json", state)
