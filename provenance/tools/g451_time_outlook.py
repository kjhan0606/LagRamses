"""Compare the G451 first-epoch forecast with elapsed times at matched L12 outputs.

This is a scheduling scenario. It does not modify simulation inputs, wall limits,
or the two direct estimates obtained from the latest 4 and 12 full updates.
"""
import argparse
import json
import math
from pathlib import Path

from g451_budget import interval
from g451_l13_history import EPOCHS
from g451_resources import read_accounting

ROOT = Path(__file__).resolve().parent.parent / "results"
REFERENCE = {
    "l": ("1801900", "1802556", "1804770", "1804836"),
    "q": ("1801899", "1802555", "1804769", "1804835"),
}
WRITERS = {"l": "1915476", "q": "1915477"}
LEGS = ("z71", "z59", "z49", "z39")


def read(path):
    return json.loads(path.read_text())


def calibration(root=ROOT):
    """Use full allocations, including restart and output costs, excluding queue waits."""
    early = read_accounting(root / "g451_z71_rehearsal_1919917/l12.psv")
    later = read_accounting(root / "g451_z49_rehearsal_1919917/later.psv")
    if early.keys() & later.keys():
        raise ValueError("Duplicate archived accounting")
    bills = {**early, **later}
    headers = read(root / "g451_first_common_expansion_20270101/archived_l12_headers.json")
    replay = read(root / "g451_l13_report_replay_1914634/report.json")
    result = {}
    for m, jobs in REFERENCE.items():
        header, branch = headers[m], replay["models"][m]
        clock = branch["measured_clock"]
        if (str(clock["job"]) != jobs[0] or clock["end_step"] != header["nstep_coarse"]
                or not math.isclose(header["aexp"], EPOCHS["epoch"], rel_tol=1e-11)
                or not math.isclose(clock["a"], header["aexp"], rel_tol=1e-11)):
            raise ValueError("Unexpected L12 reference epoch")
        elapsed = []
        for job in jobs:
            row = bills[job]
            if (row["State"] != "COMPLETED" or row["ExitCode"] != "0:0"
                    or int(row["AllocCPUS"]) != {"l": 8, "q": 16}[m] or int(row["ElapsedRaw"]) <= 0):
                raise ValueError(f"Invalid L12 allocation {job}")
            elapsed.append(int(row["ElapsedRaw"]))
        if elapsed[0] != clock["elapsed_s"]:
            raise ValueError("First-epoch Slurm and report clocks disagree")
        # At z=39 the L12 production layout changed. Extrapolate the final
        # same-rank interval per unit of the model's own integration clock.
        ratio = (interval(m, EPOCHS["z49"], EPOCHS["z39"], header)
                 / interval(m, EPOCHS["z59"], EPOCHS["z49"], header))
        costs = [*elapsed[1:], elapsed[-1] * ratio]
        forecast = branch["forecast"]["z49_reference"]
        if not math.isclose(forecast["target_a"], EPOCHS["z49"], rel_tol=1e-11):
            raise ValueError("Unexpected L12 destination")
        actual = sum(elapsed[1:]) / 3600
        direct = {n: window["hours"] for n, window in forecast["windows"].items()}
        result[m] = dict(l12_jobs=list(jobs), allocation_seconds=elapsed,
                         z49_direct_hours=direct, z49_recorded_hours=actual,
                         recorded_over_direct={n: actual / value for n, value in direct.items()},
                         last_leg_clock_ratio=ratio,
                         hour_multiplier_by_leg=dict(zip(LEGS, (v / elapsed[0] for v in costs), strict=True)))
    return result


def scenario(first_hours, reference):
    """Both branches must arrive before the next matched interval starts."""
    if set(first_hours) != set(WRITERS) or any(
            not math.isfinite(v) or v <= 0 for v in first_hours.values()):
        raise ValueError("Expected two positive first-epoch durations")
    total = {"l": 0., "q": 0.}
    paired = 0.
    output = {}
    for leg in LEGS:
        hours = {m: first_hours[m] * reference[m]["hour_multiplier_by_leg"][leg] for m in WRITERS}
        for m in hours:
            total[m] += hours[m]
        paired += max(hours.values())
        output[leg] = dict(leg_hours=hours, cumulative_model_hours=total.copy(),
                           paired_hours=paired, wait_for_peer_hours={m: paired - total[m] for m in total})
    return output


def from_status(record, reference):
    """Accept only the verified first pair. A retry of the read-only report is valid."""
    if (record.get("group") != 451 or record.get("initial_level") != 13
            or record.get("stage") != "first_common_snapshot" or record.get("verified") is not True
            or record.get("status") != "verified"
            or not math.isclose(record["aexp"], EPOCHS["epoch"], rel_tol=1e-11)):
        raise ValueError("Expected a verified G451 L13 first common snapshot")
    jobs = record["jobs"]
    if (any(jobs[m]["job_id"] != j for m, j in WRITERS.items())
            or any(jobs[m]["state"] != "COMPLETED" or jobs[m]["exit_code"] != "0:0"
                   for m in (*WRITERS, "analysis"))):
        raise ValueError("Wrong or unfinished G451 writers or analysis")
    first = {m: jobs[m]["elapsed_seconds"] / 3600 for m in WRITERS}
    return dict(basis="measured_first_allocations", first_hours=first,
                direct_windows={m: record["models"][m]["forecast"] for m in WRITERS},
                replay_of_l12_costs=scenario(first, reference))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--status", type=Path, help="verified l13-common-status.json")
    source.add_argument("--pilot", action="store_true", help="use only the initial L13 planning estimates")
    args = parser.parse_args()
    reference = calibration()
    if args.pilot:
        plan = read(ROOT / "g451_l13_first_pair_1915476_1915477/plan.json")
        first = {m: plan["models"][m]["estimated_hours"] for m in WRITERS}
        data = dict(basis="pilot_estimate_only", first_hours=first,
                    replay_of_l12_costs=scenario(first, reference))
    else:
        data = from_status(read(args.status), reference)
    print(json.dumps(dict(**data, l12_reference=reference, excludes_queue_hours=True,
                          z39_assumption="continue the z59 to z49 cost per unit of integration clock"),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
