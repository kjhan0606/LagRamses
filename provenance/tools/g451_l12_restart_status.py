"""One read-only Slurm and rank-log sample of the original G451 LLF restarts."""
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import sys

from g451_budget import interval
from g451_l13_live_status import native_rows, native_sample  # native_rows is used by the archived timing replay.
from g451_live_mesh import summarize


# job, Slurm name, target redshift, ranks, starting step and expansion, effective input SHA256
JOBS = {
    "l": ("1913267", "rar-g451-z39-l-llf32", 39, 32, 772, .020007157295233967,
          "80933a3005b2fe78c7b05297431f9278785447132f0d4320e1b1489fe81126a4"),
    "q": ("1913546", "rar-g451-z29-q", 29, 64, 779, .025,
          "c01efe7ef06a70885c850a7694789477c88103848b8736b880829215c3c1f7e0"),
}


def projection(model, rows, remaining_s, now, start, initial, target, elapsed, *, cap=512):
    """Bracket the time since the last log record using the allocation clock."""
    if not rows:
        return dict(phase="awaiting_first_complete_update")
    last = rows[-1]
    if (rows[0]["step"] <= start or rows[0]["a"] <= initial or last["step"] > start+cap
            or last["a"] > target*(1+1e-11) or not all(
                math.isfinite(r["run_s"]) and r["run_s"] > 0 and math.isfinite(r["a"]) for r in rows)):
        raise ValueError("Unexpected restart clock")
    result = dict(completed=last["step"]-start, latest=last, z=1/last["a"]-1,
                  remaining_step_budget=start+cap-last["step"])
    if math.isclose(last["a"], target, rel_tol=1e-11):
        return dict(result, phase="target_clock_seen")
    # The allocation clock includes initial staging. The difference bounds
    # how long the log could have lagged the job when accounting was sampled.
    unaccounted = max(0., elapsed-last["run_s"])
    windows = {}
    # Density parameters match the pinned baryon-only input. The LCDM
    # timing calibration uses ln(a), independent of the density parameters.
    background = dict(omega_m=.0493017, omega_l=1-.0493017, omega_k=0.)
    for n in (1, 4, 12):
        if len(rows) <= n:
            continue
        first = rows[-n-1]
        advance = interval(model, first["a"], last["a"], background)/n
        left = math.ceil(interval(model, last["a"], target, background)/advance)
        rate = (last["run_s"]-first["run_s"])/n
        seconds = rate*left
        bounds = [max(0., seconds-unaccounted), seconds]
        windows[n] = dict(seconds_per_update=rate, clock_per_update=advance, updates_left=left,
                          remaining_hours=[s/3600 for s in bounds],
                          projected_epoch_kst=[(now+timedelta(seconds=s)).isoformat(timespec="seconds")
                                               for s in bounds],
                          minimum_wall_margin_s=remaining_s-seconds, step_margin=start+cap-last["step"]-left)
    return dict(result, phase="evolving", non_solver_or_unlogged_s=unaccounted, windows=windows)


def progress(model, rows, remaining_s, now, elapsed=0.):
    _, _, z, _, start, initial, _ = JOBS[model]
    return projection(model,rows,remaining_s,now,start,initial,1/(1+z),elapsed)


def status(base, model, accounting, now, *, jobs=JOBS, cap=512):
    job, name, z, ranks, start, initial, digest = jobs[model]
    main = accounting[job]
    if main["JobName"] != name or main["JobIDRaw"] != job:
        raise ValueError("Unexpected Slurm job")
    state = main["State"].split()[0]
    result = dict(job=job, state=state, target_z=z, elapsed_s=int(main["ElapsedRaw"]))
    run = base/f"g451_z{z}_{model}_{job}"
    if state != "RUNNING":
        if state == "COMPLETED":
            result["has_verified_marker"] = (main["ExitCode"] == "0:0" and not (run/"FAILED").exists()
                                             and (run/"COMPLETE").is_file()
                                             and (run/"COMPLETE").read_text().strip() == f"G451_Z{z}_VERIFIED {model}")
        return result
    if int(main["AllocCPUS"]) != ranks or int(main["TimelimitRaw"]) <= 0:
        raise ValueError("Unexpected resources")
    remaining = 60*int(main["TimelimitRaw"])-result["elapsed_s"]
    if not (run/"rank_0.log").is_file():
        return dict(result, phase="awaiting_log")
    policy = json.loads((run/"policy.json").read_text())
    if (hashlib.sha256((run/"effective.nml").read_bytes()).hexdigest() != digest
            or policy["start_step"] != start or not math.isclose(policy["start_aexp"], initial, rel_tol=1.e-11)
            or policy["nstepmax"] != start+cap or policy["reader_ranks"] != ranks
            or policy["hydro_transport"] != "llf_sonic_minmod"
            or not math.isclose(policy["scheduled_aout"], 1/(1+z), rel_tol=1.e-11)):
        raise ValueError("Unexpected effective deck or policy")
    result["deck_sha256"] = digest
    result["remaining_allocation_s"] = remaining
    log, rows = native_sample(run/"rank_0.log", model)
    result.update(projection(model, rows, remaining, now, start, initial, 1/(1+z), result["elapsed_s"], cap=cap))
    result["mesh_census"] = summarize(log, model, rows)
    return result


if __name__ == "__main__":
    base, table = map(Path, sys.argv[1:])
    now = datetime.now().astimezone()
    with table.open() as stream:
        bills = list(csv.DictReader(stream, delimiter="|"))
    records = {bill["JobIDRaw"]:bill for bill in bills}
    if len(bills) != 2 or set(records) != {x[0] for x in JOBS.values()}:
        raise ValueError("Expected one allocation per restart")
    result = {model:status(base,model,records,now) for model in JOBS}
    result["as_of"] = now.isoformat(timespec="seconds")
    result["scope"] = ("Different destinations. At fixed speed the bounds assign the difference between Slurm "
                       "and solver clocks to unlogged progress or startup. They exclude output, validation "
                       "and future changes in speed. A one-step rate "
                       "is provisional. An epoch clock alone does not verify a checkpoint.")
    print(json.dumps(result, indent=2, allow_nan=False))
