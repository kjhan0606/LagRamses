"""Compare native hydro states and per-rank source events at fixed MPI ownership."""
from pathlib import Path
import json

import h5py

from g451_cooling_reuse_compare import compare_native_snapshots


def events(folder, n):
    tags = ("RAR_STELLAR_BIRTH_V1", "RAR_STELLAR_COMMIT_V1",
            "RAR_NATIVE_SINK_ACCRETION_V1", "RAR_AGN_LOCATION_V1")
    report = {tag: [] for tag in tags}
    for i in range(n):
        local = {tag: [] for tag in tags}
        with (folder/f"rank_{i}.log").open() as log:
            for line in log:
                fields = line.split()
                if fields and fields[0] in local:
                    local[fields[0]].append(fields[1:])
        for tag in tags:
            report[tag].append(local[tag])
    return report


def compare(model, number, ranks, target):
    out = f"output_{number:05d}/data_{number:05d}.h5"
    paths = [Path(model)/name for name in ("control", "expanded")]
    report = compare_native_snapshots([d/out for d in paths])
    if report["sinks"] < 1 or report["stars"] < 1 or abs(report["aexp"]-target) > 1.e-12:
        raise ValueError("Expected an evolved snapshot with stars and black holes")
    with h5py.File(paths[0]/out) as f:
        if int(f["header"].attrs["ncpu"].item()) != ranks:
            raise ValueError("Wrong writer layout")
        counts = f["particles/npart_per_cpu"][:]
        if counts.shape != (ranks,) or counts.sum() != f["particles"].attrs["npart_total"].item():
            raise ValueError("Inconsistent rank-local particle counts")
        report["peak_particles"] = int(counts.max())
    before, after = (events(d, ranks) for d in paths)
    report["events"] = {}
    for tag, data in before.items():
        count = sum(map(len, data))
        if not count or data != after[tag]:
            raise ValueError(f"Missing or changed {tag} in {model}")
        report["events"][tag] = count
    report["ranks"] = ranks
    report["sink_slots"] = [8, 2000]
    if model == "q":
        report["particle_slots_per_rank"] = [65536, 1048576]
    return report


if __name__ == "__main__":
    print(json.dumps(dict(l=compare("l", 3, 16, .027), q=compare("q", 2, 4, .02024)),
                     indent=2, allow_nan=False))
