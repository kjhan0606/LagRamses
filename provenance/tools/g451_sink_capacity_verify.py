"""Verify fixed workspaces from completed same-layout AGN restarts."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_qumond_cosmo_step import records
from g451_cooling_reuse_compare import compare_native_snapshots


def compare(root, workspace="sinks"):
    arms = ("control", "expanded")
    files = [root / arm / "output_00002/data_00002.h5" for arm in arms]
    result = compare_native_snapshots(files)
    if result["step"] != 8 or result["stars"] <= 0 or result["sinks"] != 2:
        raise ValueError("The common restart did not preserve the seeded stellar and sink state")
    with h5py.File(root / "seed/output_00001/data_00001.h5") as checkpoint:
        restored = int(checkpoint["sinks"].attrs["nsink"].item())
        step = int(checkpoint["header"].attrs["nstep_coarse"].item())
    if step != 4 or restored != 2:
        raise ValueError("The input checkpoint must contain both seeded black holes")

    logs = [sorted((root / arm).glob("rank_*.log")) for arm in arms]
    if any([p.name for p in paths] != [f"rank_{i}.log" for i in range(4)] for paths in logs):
        raise ValueError("The two restart arms must contain all four MPI rank logs")
    left_logs, right_logs = [[path.read_text() for path in paths] for paths in logs]
    for arm, texts in zip(arms, (left_logs, right_logs), strict=True):
        if "Run completed" not in texts[0]:
            raise ValueError(f"Missing native completion in {arm}")
    events = {}
    for name, tag, size in (
        ("agn", "RAR_AGN_LOCATION_V1", 23), ("accretion", "RAR_NATIVE_SINK_ACCRETION_V1", 52)
    ):
        a = [np.asarray(records(text, tag, size)) for text in left_logs]
        b = [np.asarray(records(text, tag, size)) for text in right_logs]
        for left, right in zip(a, b, strict=True):
            np.testing.assert_array_equal(left, right, err_msg=tag)
        counts = [len(rows) for rows in a]
        if not sum(counts):
            raise ValueError(f"No recorded {name} events")
        events[name] = dict(count=sum(counts), by_rank=counts)
        rows = np.concatenate([array for array in a if len(array)])
        if name == "agn":
            energy, gas_energy = rows[:, [16, 22]].sum(axis=0)
            if energy <= 0:
                raise ValueError("The test did not deposit AGN energy")
            np.testing.assert_allclose(energy, gas_energy, rtol=1.e-8, atol=1.e-24)
            events[name].update(requested_energy=float(energy), deposited_energy=float(gas_energy))
    report = dict(result, input_step=step, restored_sinks=restored, events=events)
    if workspace == "particles":
        workspaces = (262144, 4194304)
        for arm, slots in zip(arms, workspaces, strict=True):
            settings = (root / arm / "effective.nml").read_text().splitlines()
            if f" nparttot={slots}" not in settings or " npartmax_auto=.false." not in settings:
                raise ValueError("The restart did not use its fixed particle capacity")
        with h5py.File(files[0], "r") as handle:
            counts = handle["particles/npart_per_cpu"][:]
            if counts.shape != (4,) or counts.max() <= 0:
                raise ValueError("The fixed workspace test has no rank-local particle inventory")
        report.update(tested_particle_slots_per_rank=[slots // 4 for slots in workspaces],
                      fixed_sink_slots=2000, particles_per_rank=[int(n) for n in counts])
    else:
        report["tested_sink_capacities"] = [8, 2000]
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--workspace", choices=("sinks", "particles"), default="sinks")
    args = parser.parse_args()
    print(json.dumps(compare(args.run, args.workspace), indent=2, allow_nan=False))
