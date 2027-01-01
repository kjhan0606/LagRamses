"""Schedule sensitivity for the original G451 zoom before both z=39 outputs exist."""
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"tools"))
from g451_budget import completed_updates, interval
from g451_l12_restart_status import JOBS
from zoom_checkpoint_outlook import CLOCK


def read(name):
    return json.loads((HERE/name).read_text())


def summarize_steps(n, cost, limit_s, cap, extra_s=0.):
    if not (0 < n <= cap and all(math.isfinite(v) and v > 0 for v in (cost, limit_s))
            and 0 <= extra_s < limit_s):
        raise ValueError("Invalid integration or allocation")
    # Fixed charges are additional to n typical updates. A shortened final update
    # still consumes a full solver call.
    capacity = min(cap, math.floor((limit_s-extra_s)/cost))
    more_steps = math.ceil(n*1.25)
    stressed = extra_s + more_steps*cost*1.25
    stress = dict(updates=more_steps, hours=stressed/3600, wall_margin_s=limit_s-stressed,
                  step_margin=cap-more_steps, fits=stressed <= limit_s and more_steps <= cap)
    return dict(increase_each_by_25_percent=stress, updates=n, seconds_per_step=cost, hours=(extra_s+n*cost)/3600,
                wall_limit_hours=limit_s/3600, step_limit=cap,
                maximum_steps_at_current_cost=capacity, spare_steps=capacity-n,
                maximum_seconds_per_step_at_current_advance=(limit_s-extra_s)/n,
                fixed_charges_seconds=extra_s)


def calendar(left, right, handoff, delay=0):
    """A queued QUMOND advance does not wait for the z=39 pair."""
    if delay < 0:
        raise ValueError("Waiting time must be nonnegative")
    l_end = left+timedelta(seconds=delay)
    if left < handoff or right.tzinfo is None or handoff.tzinfo is None:
        raise ValueError("Invalid clock")
    return dict(lcdm_finish=l_end.isoformat(timespec="seconds"),
                qumond_finish=right.isoformat(timespec="seconds"),
                both_by=max(l_end,right).isoformat(timespec="seconds"),
                limiting_model="l" if l_end >= right else "q",
                additional_lcdm_delay_before_it_limits_s=max(0., (right-l_end).total_seconds()))


def observed_windows(rows, model, background, initial, target, fixed_s, limit_s, cap, n):
    """Apply each consecutive n-step rate to the same future expansion interval."""
    gap = interval(model, initial, target, background)
    cases = []
    for left, right in zip(rows, rows[n:]):
        start, a, t = left
        end, b, u = right
        assert end-start == n and b > a and u > t
        advance = interval(model, a, b, background)/n
        count = math.ceil(gap/advance)
        cost = (u-t)/n
        seconds = fixed_s+cost*count
        cases.append(dict(start=start, end=end, steps=count, seconds_per_update=cost,
                          hours=seconds/3600, fits=seconds <= limit_s and count <= cap))
    return dict(samples=len(cases), outside_limits=sum(not row["fits"] for row in cases),
                shortest_hours=min(row["hours"] for row in cases),
                longest=max(cases, key=lambda row:row["hours"]))


def measure():
    status = read("status.json")
    now = datetime.fromisoformat(status["as_of"])
    active = status["l"]
    assert active["job"] == JOBS["l"][0] and active["state"] == "RUNNING"
    assert status["q"]["job"] == JOBS["q"][0] and status["q"]["state"] == "PENDING"
    jobs = {row[0]: row for row in csv.reader((HERE/"latest.psv").read_text().splitlines(), delimiter="|")}
    assert all(jobs[j][1] == name and jobs[j][2] == status[m]["state"]
               for m,(j,name,*_) in JOBS.items())
    assert jobs["1922309"][-1] == "afterok:1913267(unfulfilled)"
    assert jobs["1913546"][2] == "PENDING" and jobs["1913546"][-1] == "(null)"
    q_start = datetime.fromisoformat(jobs["1913546"][3]).replace(tzinfo=now.tzinfo)
    assert q_start >= now
    with (HERE/"slurm.psv").open() as stream:
        bills = {x["JobIDRaw"]: x for x in csv.DictReader(stream, delimiter="|")}
    for m,(j,name,*_) in JOBS.items():
        assert bills[j]["JobName"] == name and bills[j]["State"] == status[m]["state"]
        assert int(bills[j]["ElapsedRaw"]) == status[m]["elapsed_s"]
    q_limit = int(bills[status["q"]["job"]]["TimelimitRaw"])*60
    l_limit = int(bills[active["job"]]["TimelimitRaw"])*60-active["elapsed_s"]
    assert l_limit == active["remaining_allocation_s"]
    # Reconstruct only the recorded prefix, even after later updates arrive.
    run = Path("/gpfs/kjhan/RAR_QUMOND/runs/g451_z39_l_1913267")
    assert hashlib.sha256((run/"effective.nml").read_bytes()).hexdigest() == active["deck_sha256"] == JOBS["l"][-1]
    with (run/"rank_0.log").open("rb") as f:
        data = f.read(2*1024*1024)
    last = list(CLOCK.finditer(data))[active["completed"]-1]
    data = data[:last.end()]
    rows = list(completed_updates(data.splitlines(keepends=True),"l"))
    assert [r[0] for r in rows] == list(range(773,active["latest"]["step"]+1))
    _, a, wall = rows[-1]
    assert wall == active["latest"]["run_s"] and a == active["latest"]["a"]
    reference = read("../g451_z39_q_diagnosis_1913386/q_z29_budget.json")
    assert reference["last_job"] == "1910324" and reference["target_z"] == 29
    q = reference["full_window_estimate"]
    parent = run.parent/"g451_z39_q_1910324"
    with (parent/"rank_0.log").open("rb") as f:
        qdata = f.read(16*1024*1024)
    qhash = hashlib.sha256(qdata).hexdigest()
    assert qhash+"  rank_0.log" in (parent/"logs.sha256").read_text().splitlines()
    qrows = list(completed_updates(qdata.splitlines(keepends=True), "q"))
    assert len(qrows) == 158 and qrows[-1][0] == 779 and math.isclose(qrows[-1][1], .025)
    # Drop the last interval since the target expansion can truncate its step.
    qrows = qrows[:-1]
    info = parent/"output_00005/info_00005.txt"
    assert (hashlib.sha256(info.read_bytes()).hexdigest()+"  output_00005/info_00005.txt"
            in (parent/"checkpoint.sha256").read_text().splitlines())
    background = dict(tuple(t.strip() for t in line.split("=",1))
                      for line in info.read_text().splitlines() if "=" in line)
    report = dict(qumond_prefix_sha256=qhash, as_of=now.isoformat(), lcdm_prefix_sha256=hashlib.sha256(data).hexdigest(),
                  qumond_queue_estimate=q_start.isoformat(), windows={})
    for n in (4, 12):
        step, start, before = rows[-1-n]
        advance = math.log(a/start)/n
        cost = (wall-before)/n
        n39 = math.ceil(math.log(.025/a)/advance)
        n29 = math.ceil(math.log((1/30)/.025)/advance)
        assert n39 == active["windows"][str(n)]["updates_left"]
        assert math.isclose(cost, active["windows"][str(n)]["seconds_per_update"])
        current = summarize_steps(n39, cost, l_limit, active["remaining_step_budget"])
        planned_s = rows[0][2]+(n29-1)*cost
        # The time request will be recalculated after the real z39 write.
        hours = min(46, math.ceil(1.5*planned_s/3600))
        continuation = summarize_steps(n29, cost, hours*3600, 512, rows[0][2]-cost)
        qw = q["windows"][str(n)]
        qumond = summarize_steps(qw["steps"],qw["step_s"],q_limit,512,
                                 q["startup_and_tail_s"]-qw["step_s"])
        assert math.isclose(qumond["hours"],qw["hours"])
        left39 = now+timedelta(hours=current["hours"])
        left29 = left39+timedelta(hours=continuation["hours"])
        right29 = q_start+timedelta(hours=qumond["hours"])
        historical = dict(
            l39=observed_windows(rows,"l",{},a,.025,0.,l_limit,active["remaining_step_budget"],n),
            l29=observed_windows(rows,"l",{},.025,1/30,continuation["fixed_charges_seconds"],hours*3600,512,n),
            q29=observed_windows(qrows,"q",background,.025,1/30,qumond["fixed_charges_seconds"],q_limit,512,n))
        assert math.isclose(observed_windows(qrows[-n-1:],"q",background,.025,1/30,
                            qumond["fixed_charges_seconds"],q_limit,512,n)["shortest_hours"], qw["hours"])
        report["windows"][n] = dict(observed_rates=historical, lcdm_to_z39=current, lcdm_z39_clock=left39.isoformat(timespec="seconds"),
                                  conditional_lcdm_z39_to_z29=continuation, qumond_z39_to_z29=qumond,
                                  no_additional_delay=calendar(left29,right29,left39),
                                  one_hour_lcdm_delay=calendar(left29,right29,left39,3600))
    return report


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(measure(), indent=2, allow_nan=False))
