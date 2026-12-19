"""Compare an HDF5 restart with both original paths on a shared midpoint."""
import json
import math
from pathlib import Path
import sys

import h5py


def header(root, number):
    path = root / f"output_{number:05d}" / f"data_{number:05d}.h5"
    keys = ("nstep_coarse", "time", "aexp", "aexp_old", "epot_tot_old",
            "epot_tot_int", "const", "mass_tot_0", "mass_sph")
    with h5py.File(path) as f:
        row = {key: f["header"].attrs[key].item() for key in keys}
    assert all(map(math.isfinite, row.values()))
    return row


def check(midpoint, continuous, old, fixed):
    assert midpoint["nstep_coarse"] == 10 and continuous["nstep_coarse"] == 11
    for key in ("time", "aexp", "nstep_coarse"):
        assert old[key] == fixed[key] == continuous[key]
    for key in ("mass_tot_0", "mass_sph", "const"):
        assert old[key] == fixed[key] == continuous[key] == midpoint[key]
    for key in ("aexp_old", "epot_tot_old", "epot_tot_int"):
        assert old[key] == midpoint[key] and continuous[key] != midpoint[key]
    assert fixed["aexp_old"] == continuous["aexp_old"] == midpoint["aexp"]
    assert midpoint["aexp_old"] < midpoint["aexp"] < continuous["aexp"]
    start = midpoint["epot_tot_int"]
    delta = continuous["epot_tot_int"] - start
    diagnostics = {}
    for name, state in [("continuous", continuous), ("repaired", fixed)]:
        predicted = (0.5 * (midpoint["epot_tot_old"] + state["epot_tot_old"])
                     * math.log(midpoint["aexp"] / midpoint["aexp_old"]))
        measured = state["epot_tot_int"] - start
        assert predicted != 0 and math.isclose(measured, predicted, rel_tol=1e-11)
        diagnostics[name] = dict(predicted=predicted, measured=measured)
    # The gravity solution itself can change upon restart. Check this
    # separately from the trapezoid identity for each trajectory.
    ratio = abs((fixed["epot_tot_int"] - continuous["epot_tot_int"]) / delta)
    return dict(midpoint=midpoint, continuous=continuous, original_restart=old,
                repaired_restart=fixed, increments=diagnostics, residual_over_increment=ratio)


if __name__ == "__main__":
    prior = Path(sys.argv[1])
    mid = header(prior / "continuous", 2)
    ref = header(prior / "continuous", 3)
    old = header(prior / "split", 3)
    new = header(Path("split"), 3)
    result = check(mid, ref, old, new)
    for factor in [0, 2]:
        bad = dict(new, epot_tot_int=mid["epot_tot_int"] +
                   factor * (new["epot_tot_int"] - mid["epot_tot_int"]))
        try:
            check(mid, ref, old, bad)
        except AssertionError:
            continue
        raise AssertionError("Accepted a missing or duplicated trapezoid")
    print(json.dumps(result, indent=2, allow_nan=False))
