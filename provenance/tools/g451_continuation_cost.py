"""Read-only resource projection for the original G451 transition from z=29 to 24."""
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys

from g451_budget import interval, project
from g451_l13_live_status import native_rows
from g451_z29_status import KST, WRITERS, sample

PLAN = "77950aea1e77523ba96d1d20841bd24d01b0131ddb1eb181220a08827c1a0ccd"
JOBS = {"l": "1923828", "q": "1913546", "pair": "1923829"}
TRANSFER = "4f376b2c7510a21cde486a18b396248b045773af6d7fd5f795a2bb89d0ba62df"
BACKGROUND = dict(omega_m=.0493017, omega_l=.9506983, omega_k=0.)
SCALE = 1/30


def require(ok, why):
    if not ok:
        raise ValueError(why)


def clock(model, rows, saved):
    """Use only consecutive completed updates. Omit an output-aligned final step."""
    if saved is not None:
        rows = [row for row in rows if row["step"] <= saved["step"]]
        require(rows and rows[-1]["step"] == saved["step"] and
                math.isclose(rows[-1]["a"], SCALE, rel_tol=1.e-11), "missing saved clock")
        rows = rows[:-1]
    require(len(rows) > 12, "not enough full steps")
    tail = rows[-13:]
    for prev, cur in zip(tail, tail[1:]):
        require(cur["step"] == prev["step"]+1 and 0 < prev["a"] < cur["a"] < SCALE
                and 0 < prev["run_s"] < cur["run_s"] < math.inf, "invalid timing window")
    result = {}
    for n in (4, 12):
        a, b = tail[-n-1], tail[-1]
        result[n] = dict(step_s=(b["run_s"]-a["run_s"])/n,
                         advance=interval(model, a["a"], b["a"], BACKGROUND)/n)
    return result


def rates(model, live, old, rows):
    if live["state"] == "PENDING":
        return "previous_z39", {n: {k: old["windows"][str(n)][k] for k in ("step_s", "advance")}
                                for n in (4, 12)}
    require(live["state"] in ("RUNNING", "COMPLETED"), "failed or unknown writer")
    if live["state"] == "COMPLETED":
        require(live.get("checkpoint"), "unverified writer")
        return "saved_z29", clock(model, rows, live["checkpoint"])
    require(live.get("phase") == "evolving" and live["deck_sha256"] == WRITERS[model][-1],
            "not a measured in-flight writer")
    require(len(rows) and rows[-1] == live["latest"], "inconsistent log sample")
    require(4 in live["windows"] and 12 in live["windows"], "waiting for 12 full intervals")
    for n in (4, 12):
        w = live["windows"][n]
        require(w["step_margin"] >= 0 and w["minimum_wall_margin_s"] > 0, "current interval at risk")
    return "live_z29", clock(model, rows, None)


def added_storage(model):
    """GiB per rank. Use the same conservative allowances as g451_same.budget."""
    require(model in ("l", "q"), "wrong model")
    sinks = (2000-8)*8192
    particles = (1048576-65536)*256 if model == "q" else 0
    return (sinks+particles)/1024**3


def projection(model, rate, fixed, peak, requested, *, expanded=False):
    """Apply the pinned controller's 512-step, 46-hour and 1.25 times peak RSS limits."""
    require(0 < fixed < math.inf and 0 < peak < math.inf and requested in (6, 10), "bad resources")
    require(set(rate) == {4, 12} and all(0 < x[k] < math.inf for x in rate.values()
            for k in ("step_s", "advance")), "missing timing evidence")
    parent = dict(a=SCALE, first_s=fixed, after_endpoint_s=0.)
    result = project([(parent, rate, BACKGROUND)], model, 1/25, step_limit=512)
    hours = min(46, math.ceil(1.5*result["longest_hours"]))
    extra = added_storage(model) if expanded else 0.
    return dict(rates=rate, estimated_hours={n:w["hours"] for n,w in result["windows"].items()},
                estimated_steps={n:w["steps"] for n,w in result["windows"].items()},
                overhead_proxy_s=fixed, proposed_wall_hours=hours,
                projected_time_and_step_limits_ok=result["below_limits"],
                peak_task_gib=peak, requested_task_gib=requested,
                workspace_gib_per_rank=extra, estimated_task_gib=peak*1.25+extra,
                additional_peak_before_memory_limit_gib=(requested-extra)/1.25-peak,
                projected_memory_ok=peak*1.25+extra <= requested)


def storage(sizes, free):
    require(set(sizes) == {"l","q"} and all(d["bytes"] > 0 and d["source"] in ("z29", "z39")
            for d in sizes.values()), "unverified output sizes")
    total = sum(d["bytes"] for d in sizes.values())
    floor = 2*total + 8*1024**3
    return dict(previous_bytes_by_model=sizes, estimated_pair_bytes=total, required_free_above_bytes=floor,
                free_bytes=free, enough_space_at_current_sizes=free > floor)


def read_psv(path, key):
    with path.open() as stream:
        data = list(csv.DictReader(stream, delimiter="|"))
    table = {r[key]:r for r in data}
    require(len(data) == len(table), "duplicate accounting row")
    return table


def evidence(runs, logs):
    source = runs.parent/"analysis/g451_forward_1923299"
    plan = (source/"plan.json").read_bytes()
    require(hashlib.sha256(plan).hexdigest() == PLAN and
            json.loads((source/"jobs.json").read_bytes()) == JOBS, "wrong production history")
    old = json.loads(plan)
    # The original controller receipt is immutable. Verify the pending transfer separately.
    transfer = runs.parent/"analysis/g451_z29_transfer_1923829"
    record = (transfer/"transfer.json").read_bytes()
    require(not (transfer/"FAILED").exists() and
            (transfer/"COMPLETE").read_text().strip()=="G451_Z29_TRANSFER_VERIFIED" and
            hashlib.sha256(record).hexdigest()==TRANSFER, "wrong continuation controller")
    replacement = json.loads(record)
    bills = read_psv(logs/"accounting.psv", "JobIDRaw")
    rss = read_psv(logs/"usage.psv", "JobID")
    live = sample(runs, [bills[JOBS[m]] for m in "lq"], datetime.now(KST))
    result, sizes = {}, {}
    for m in "lq":
        job, _, _, ranks, *_, sha = WRITERS[m]
        info = old["models"][m]
        require(info["effective_sha256"] == sha, "wrong initial plan")
        resource = info["resources"]
        previous = resource["full_window_estimate"]
        run = runs/f"g451_z29_{m}_{job}"
        state = live[m]
        rows = [] if state["state"] == "PENDING" else native_rows(run/"rank_0.log", m)
        if state.get("phase") == "evolving":
            rows = [r for r in rows if r["step"] <= state["latest"]["step"]]
        origin, rate = rates(m, state, previous, rows)
        measured = None
        overhead = previous["startup_and_tail_s"]
        if state["state"] != "PENDING":
            entry = (rss if origin == "live_z29" else bills)[job+".0"]
            maximum = entry["MaxRSS"]
            require(int(entry["NTasks"]) == ranks and maximum.endswith("K"), "missing per-task peak")
            measured = int(maximum[:-1])/1024**2
            require(measured > 0, "empty memory reading")
            if origin == "saved_z29":
                saved = state["checkpoint"]
                require(rows[0]["step"] == WRITERS[m][4]+1, "missing startup clock")
                last, = [r for r in rows if r["step"] == saved["step"]]
                require(state["elapsed_s"] >= last["run_s"], "inconsistent elapsed time")
                overhead = rows[0]["run_s"] + state["elapsed_s"]-last["run_s"]
        sizes[m] = dict(bytes=state["checkpoint"]["checkpoint_bytes"], source="z29") if "checkpoint" in state else dict(
            bytes=resource["last_interval"]["bytes"], source="z39")
        peak = max(measured or 0., resource["previous_rank_peak_gib"])
        preview = rows[-13:] if origin == "live_z29" else []
        if origin == "saved_z29":
            preview = [r for r in rows if r["step"] <= state["checkpoint"]["step"]][-14:]
        result[m] = dict(basis=origin, current_peak_gib=measured, sampled_steps=preview,
                         previous_peak_gib=resource["previous_rank_peak_gib"],
                         **projection(m, rate, overhead, peak, resource["requested_per_rank_gib"], expanded=True))
    space = storage(sizes, shutil.disk_usage(runs).free)
    return dict(time=live["as_of"], z29=live, z24=result, storage=space, source_plan_sha256=PLAN,
                paired_controller=replacement["jobs"][JOBS["pair"]], controller_revision=replacement["controller"],
                interpretation="Planning only. No launch. Pending rates and missing startup or output costs "
                "use the preceding z39 jobs. Memory includes the larger observed peak and the added slots. The controller "
                "recomputes resources from both verified z29 outputs. Queue delays excluded.")


if __name__ == "__main__":
    print(json.dumps(evidence(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
