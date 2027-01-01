"""Assess the G451 z=39 time sensitivity to LLF transport and MPI layout."""
import argparse
from copy import deepcopy
import csv
import hashlib
import json
import math
from pathlib import Path

from g451_time_outlook import EPOCHS, ROOT, calibration, from_status, read, scenario

Z49 = EPOCHS["z49"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked(parent, name, manifest="artifacts.sha256"):
    content = (parent / name).read_bytes()
    line = f"{hashlib.sha256(content).hexdigest()}  {name}"
    require(line in (parent / manifest).read_text().splitlines(), f"Unsealed {name}")
    return content


def duration(path, job, ranks):
    with path.open() as data:
        row, = [r for r in csv.DictReader(data, delimiter="|")
                if r.get("JobIDRaw", r.get("JobID")) == str(job)]
    require(row["State"] == "COMPLETED" and row.get("ExitCode", "0:0") == "0:0"
            and int(row["AllocCPUS"]) == ranks and int(row["ElapsedRaw"]) > 0, str(job))
    return int(row["ElapsedRaw"])


def completed_lcdm(run, accounting):
    """Use only a certified LLF32 allocation, never the earlier rejected HLLC run."""
    if (run.name != "g451_z39_l_1913267" or (run/"FAILED").exists()
            or (run/"COMPLETE").read_text().strip() != "G451_Z39_VERIFIED l"):
        raise ValueError("Missing certified LCDM LLF32 output")
    policy = json.loads(checked(run, "policy.json"))
    state = json.loads(checked(run, "summary.json"))
    require(policy["route"] == "llf32" and policy["hydro_transport"] == "llf_sonic_minmod"
            and policy["start_step"] == 772 and policy["reader_ranks"] == 32
            and math.isclose(policy["start_aexp"], Z49, rel_tol=1.e-11)
            and state["model"] == "l" and math.isclose(state["aexp"], .025, rel_tol=1.e-11)
            and 772 < state["step"] <= policy["nstepmax"], "Unexpected LCDM LLF32 interval")
    return duration(accounting, 1913267, 32)


def llf_tail(archive, live=None):
    l = read(archive/"g451_llf32_restart_1913181/comparison.json")
    require(l["input_step"] == 772 and l["completed_updates"] == 2 and
            l["hydro_transport"] == "llf_sonic_minmod" and (l["reference_ranks"], l["tested_ranks"]) == (8,32),
            "Unexpected LCDM LLF probe")
    advance = math.log(l["comparisons"]["after_cooling"]["final_aexp"]/Z49)/2
    steps = math.ceil(math.log(.025/Z49)/advance)
    ls = l["second_update_speedup"]
    require(steps > 0 and math.isclose(ls, l["seconds_per_update"]["reference"][1] /
                                       l["seconds_per_update"]["candidate"][1]), "Invalid LCDM ratio")
    l_seconds = steps*l["seconds_per_update"]["candidate"][1]
    l_source = "two_step_probe_1913181_excludes_startup_and_io"
    if live is not None:
        l_seconds = live
        l_source = "completed_llf32_1913267"
    q = read(archive/"g451_recovery_overlap_1910320/comparison.json")
    require(q["shared_updates"] == 27 and q["last_common_completed_state"] == 648, "Unexpected overlap")
    qs = q["wall_seconds_per_coarse_step_16"]/q["wall_seconds_per_coarse_step_64"]
    require(math.isclose(qs, q["ratio_of_wall_times"]) and min(ls, qs) > 0, "Invalid MPI ratio")
    root = archive/"g451_z39_q_diagnosis_1913386"
    last = read(root/"q_z29_budget.json")["last_interval"]
    q_seconds = duration(root/"q_parent_accounting.psv", 1910324, 64)
    require(last["job"] == 1910324 and last["elapsed_s"] == q_seconds and last["start_a"] == Z49
            and math.isclose(last["a"], .025) and last["start_step"] == 621 and last["end_step"] == 779,
            "Wrong LLF timing")
    return dict(l=dict(seconds=l_seconds, source=l_source, speedup=ls, speedup_source="second_LLF_update_1913181"),
                q=dict(seconds=q_seconds, source="completed_llf64_1910324", speedup=qs,
                       speedup_source="HLLC_shared_prefix_only_1907888_1910061"))


def sensitivity(report=None, live=None):
    reference = calibration()
    if report is None:
        plan = read(ROOT/"g451_l13_first_pair_1915476_1915477/plan.json")
        first = {m: plan["models"][m]["estimated_hours"] for m in "lq"}
        data = dict(basis="pilot_estimate_only", first_hours=first,
                    replay_of_l12_costs=scenario(first, reference))
    else:
        data = from_status(report, reference)
        first = data["first_hours"]
    tail = llf_tail(ROOT, live)
    baseline = data["replay_of_l12_costs"]
    comparisons = {}
    for key in ("overlap", "ideal"):
        revised = deepcopy(reference)
        for m, row in revised.items():
            # L12 first epoch ran on 8/16 ranks, its LLF leg on 32/64.
            # Undo that one layout change before transferring the ratio to L13.
            factor = tail[m]["speedup"] if key == "overlap" else 4.
            row["hour_multiplier_by_leg"]["z39"] = (
                tail[m]["seconds"] * factor / row["allocation_seconds"][0])
        leg = scenario(first, revised)["z39"]
        leg["paired_change_hours"] = leg["paired_hours"] - baseline["z39"]["paired_hours"]
        comparisons[key] = leg
    return dict(**data, llf_reference=tail, llf_z39=comparisons,
                scope="Hours from first common output, assuming concurrent starts at each leg. "
                      "No queue, analysis delays or additional split costs. Overlap and ideal MPI "
                      "scaling are sensitivity tests, not uncertainty limits. The QUMOND speedup "
                      "uses timings only from the common HLLC prefix before failure.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--pilot", action="store_true")
    source.add_argument("--status", type=Path)
    p.add_argument("--completed-lcdm", nargs=2, type=Path, metavar=("RUN", "ACCOUNTING"))
    args = p.parse_args()
    record = None
    if args.status:
        record = json.loads(checked(args.status.parent, args.status.name))
    live = completed_lcdm(*args.completed_lcdm) if args.completed_lcdm else None
    print(json.dumps(sensitivity(record, live), indent=2, allow_nan=False))
