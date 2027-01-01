"""Check an endpoint capture and the next QUMOND restart in the two-body fixture."""

import json
import math
from pathlib import Path

import h5py

from g451_cooling_reuse_compare import compare_native_snapshots
from validate_smbh_capture_ledger import validate_ledger


def read_arm(arm, should_capture, final_sinks):
    tokens = [line.split() for line in (arm / "rank_0.log").read_text().splitlines()]
    events = [(i, row[1:]) for i, row in enumerate(tokens) if row[:1] == ["RAR_QUMOND_CAPTURE_V1"]]
    sources = [row for row in tokens if row[:1] == ["RAR_NATIVE_SINK_SOURCE_V1"]]
    if not sources or int(sources[-1][3]) != final_sinks:
        raise ValueError(f"Unexpected final QUMOND source catalogue in {arm}")
    ledger = arm / "smbh_capture_ledger_v1.jsonl"
    blocks = []
    if ledger.exists():
        report = validate_ledger(ledger, captures=blocks)
        if not report.valid or report.duplicate_events:
            raise ValueError(f"Invalid or repeated capture ledger in {arm}")
    if len(events) != int(should_capture) or len(blocks) != len(events):
        raise ValueError(f"Unexpected number of QUMOND captures in {arm}")
    if not should_capture:
        return

    i, (step, time, incoming, remaining, loss) = events[0]
    event = blocks[0]
    if (event.begin["nstep_coarse"] != int(step) or (incoming, remaining) != ("2", "1")
            or {m["sink_id"] for m in event.members} != {1, 2} or event.begin["primary_sink_id"] != 2):
        raise ValueError(f"Unexpected capture or survivor in {arm}")
    if not math.isfinite(float(loss)) or float(loss) <= 0.:
        raise ValueError("The tangential encounter must shed relative kinetic energy")
    feedback = ["RAR_NATIVE_SINK_INVENTORY_V1", "after_feedback", step, time, incoming]
    source = ["RAR_NATIVE_SINK_SOURCE_V1", step, time, remaining]
    if (not any(row[:5] == feedback for row in tokens[:i])
            or not any(row[:4] == source for row in tokens[i + 1:])):
        raise ValueError("The old roster must receive feedback and the remnant must source the next force")
    return dict(step=int(step), survivor=2, relative_kinetic_loss_code=float(loss))


def output(arm, number):
    label = f"{number:05}"
    directory = arm / f"output_{label}"
    if (directory / "COMPLETE").read_text().strip() != label:
        raise ValueError(f"Incomplete checkpoint in {directory}")
    return directory / f"data_{label}.h5"


def check(root):
    continuous = root / "continuous"
    restarted = root / "resume"
    captures = dict(serial=read_arm(root / "serial", True, 1), mpi=read_arm(continuous, True, 1))
    read_arm(root / "separated", False, 2)
    read_arm(restarted, False, 1)
    if captures["serial"]["step"] != captures["mpi"]["step"]:
        raise ValueError("The capture must occur at the same step on one and four ranks")
    if (restarted / "rank_0.log").read_text().count("RAR_QUMOND_RESTART_CLOCK_V1") != 1:
        raise ValueError("Missing verified QUMOND restart clock")
    checkpoint = output(continuous, 1)
    with h5py.File(checkpoint, "r") as native:
        header = native["header"].attrs
        if (int(header["nstep_coarse"].item()) != 2 or int(header["qumond_source_generation"].item()) != 2
                or int(header["qumond_source_mode"].item()) != 139
                or int(native["sinks"].attrs["nindsink"].item()) != 2 or native["sinks/idsink"][:].tolist() != [2]):
            raise ValueError("The first checkpoint must store the completed capture and refreshed field")
    final = (output(continuous, 2), output(restarted, 2))
    comparison = compare_native_snapshots(final, relative_roundoff=1.e-6)
    if comparison["step"] != 4 or comparison["sinks"] != 1:
        raise ValueError("The uninterrupted and resumed runs must reach the same one-sink endpoint")
    return dict(capture=captures, restarted=comparison)


if __name__ == "__main__":
    print(json.dumps(check(Path.cwd()), indent=2, allow_nan=False))
