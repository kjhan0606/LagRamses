"""Joint two-interval check for uniform FDM with no collisionless particles."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_fdm_first_force import check_force
from check_fdm_wave_step import read_step
from check_fdm_clock import audit


def refresh(root):
    lines = (root/"run.log").read_text().splitlines()
    with h5py.File(root/"output_00001/data_00001.h5") as initial:
        level = int(np.asarray(initial["header"].attrs["levelmin"]).item())
    clock = audit(lines, level, 2)
    if (not clock["matched"] or set(clock["levels"])!={level}
            or clock["levels"][level]["representation"]!="wave"):
        raise ValueError("Expected two uniform synchronized wave intervals")
    rows = [line.split("RAR_FDM_CLOCK_V1",1)[1].split() for line in lines if "RAR_FDM_CLOCK_V1" in line]
    force, wave = [], []
    for start, row in enumerate(rows):
        force.append(check_force(root, start))
        replay = read_step(root, start)
        if replay["clock"] not in ("elapsed_interval","equal_intervals"):
            raise ValueError("Lagged wave update")
        for j in (0,1):
            i = start+1+j
            with h5py.File(root/f"output_{i:05d}/data_{i:05d}.h5") as h:
                time = float(np.asarray(h["header"].attrs["time"]).item())
            if time != float(row[5+j]):
                raise ValueError("Driver and snapshot time disagree")
        np.testing.assert_allclose([float(row[i]) for i in (7,8,9)],replay["elapsed"],rtol=1.e-13,atol=0.)
        wave.append(replay)
    resolved = all(force[1][key+"_update"]["resolved"] for key in ("wave","gas"))
    return dict(clock=clock, force=force, wave=wave, both_source_updates_resolved=resolved)


if __name__=="__main__":
    result = refresh(Path(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False))
    if not result["both_source_updates_resolved"]:
        raise SystemExit("Source refresh inconclusive at the force tolerance")
