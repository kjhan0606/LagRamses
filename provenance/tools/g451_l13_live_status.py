"""Report G451 allocation and extrapolate the first common output from live steps."""
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import re
import sys

from g451_budget import completed_updates, interval
from g451_l13_common_status import TERMINAL, slurm_time
from g451_l13_history import EPOCHS
from zoom_checkpoint_outlook import CLOCK


TARGET = EPOCHS["epoch"]
TAIL_BYTES = 16 * 1024 * 1024


def native_sample(log_path, model):
    """Read a bounded log prefix ending at a newline, skipping a truncated first block."""
    with log_path.open("rb") as stream:
        size = stream.seek(0, 2)
        start = max(0, size - TAIL_BYTES)
        stream.seek(start)
        log = stream.read(size - start)
    log = log[:log.rfind(b"\n") + 1]
    offset = 0
    if start:
        anchor = CLOCK.search(log)
        if anchor is None:
            return b"", []
        offset = anchor.end()
    rows = [dict(step=n, a=a, run_s=wall)
            for n, a, wall in completed_updates(log[offset:].splitlines(keepends=True), model)]
    if any(b["step"] != a["step"] + 1 or b["a"] <= a["a"] or b["run_s"] <= a["run_s"]
           for a, b in zip(rows, rows[1:])):
        raise ValueError("Nonconsecutive coarse-step records in the G451 log")
    return log[offset:], rows


def native_rows(log_path, model):
    return native_sample(log_path, model)[1]


def background(deck):
    def value(name):
        match, = re.findall(rf"(?im)^\s*{name}\s*=\s*([^\s!,]+)", deck)
        return float(match.replace("D", "E").replace("d", "e"))

    if (value("noutput") != 1 or not math.isclose(value("aout"), TARGET, rel_tol=1e-11)):
        raise ValueError("The running deck does not request the common G451 epoch")
    om, ol = value("omega_m"), value("omega_l")
    return dict(omega_m=om, omega_l=ol, omega_k=1. - ol - om)


def timing(run, model):
    try:
        rows = native_rows(run / "rank_0.log", model)
        deck = (run / "effective.nml").read_text()
    except FileNotFoundError:
        return {}
    cosmology = background(deck)
    if not rows:
        return {}
    latest = rows[-1]
    a = latest["a"]
    report = dict(completed_steps=latest["step"], scale_factor=a, redshift=1. / a - 1.)
    if a >= TARGET or math.isclose(a, TARGET, rel_tol=1e-11):
        return dict(report, integration_status="at_requested_epoch")
    windows = {}
    for n in (4, 12):
        if len(rows) <= n:
            continue
        before = rows[-n - 1]
        wall = latest["run_s"] - before["run_s"]
        advanced = interval(model, before["a"], a, cosmology)
        steps = math.ceil(n * interval(model, a, TARGET, cosmology) / advanced)
        windows[str(n)] = dict(coarse_step_seconds=wall / n, steps_remaining=steps,
                               remaining_hours=steps * wall / n / 3600.)
    return dict(report, integration_status="evolving", timing_windows=windows)


def read_live_jobs(accounting, expected, now):
    with accounting.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="|"))
    ids = {row["JobIDRaw"]: row for row in rows}
    if len(rows) != len(ids) or set(ids) != set(expected.values()):
        raise ValueError("Slurm accounting did not identify the two G451 jobs")
    jobs = {}
    for model, ident in expected.items():
        row = ids[ident]
        if row["JobName"] != f"rar-g451-l13-epoch-{model}":
            raise ValueError("Unexpected G451 job name")
        state = row["State"].split()[0]
        elapsed = int(row["ElapsedRaw"])
        start = slurm_time(row["Start"])
        if (state in {"PENDING", "CONFIGURING"} or not start or
                datetime.fromisoformat(start) > now or (state in TERMINAL and elapsed == 0)):
            start = None
        jobs[model] = dict(job_id=ident, state=state, exit_code=row["ExitCode"], started_at=start,
                           ended_at=slurm_time(row["End"]) if state in TERMINAL else None,
                           elapsed_seconds=elapsed, wall_limit_minutes=int(row["TimelimitRaw"]))
    return jobs


def status(base, event, left, right, accounting, now):
    jobs = read_live_jobs(accounting, {"l": left, "q": right}, now)
    result = dict(group=451, initial_level=13, stage="first_common_progress", event=event,
                  sampled_at=now.isoformat(), target_a=TARGET, target_redshift=1. / TARGET - 1., jobs=jobs)
    if event == "start":
        q = jobs["q"]
        state = "started" if q["started_at"] else "waiting"
        if q["state"] in TERMINAL and not q["started_at"]:
            state = "terminal"
        return dict(result, status=state)

    estimates = {}
    for model, row in jobs.items():
        if row["state"] == "COMPLETED" and row["exit_code"] == "0:0" and row["ended_at"]:
            estimates[model] = (datetime.fromisoformat(row["ended_at"]),) * 2
        elif row["state"] == "RUNNING" and row["started_at"]:
            run = base / "runs" / f"g451_l13_epoch_{model}_{row['job_id']}"
            row.update(timing(run, model))
            hours = [w["remaining_hours"] for w in row.get("timing_windows", {}).values()]
            if hours:
                estimates[model] = tuple(now + timedelta(hours=h) for h in (min(hours), max(hours)))
                row["remaining_allocation_hours"] = max(0., row["wall_limit_minutes"] / 60. -
                                                        row["elapsed_seconds"] / 3600.)

    if len(estimates) == 2:
        if all(row["state"] == "COMPLETED" for row in jobs.values()):
            return dict(result, status="producers_completed")
        early, late = (max(bound) for bound in zip(*estimates.values(), strict=True))
        wait = [max(0., (t - now).total_seconds() / 3600.) for t in (early, late)]
        return dict(result, status="measured", common_estimated_finish=[early.isoformat(), late.isoformat()],
                    common_remaining_hours=wait)
    if any(row["state"] in TERMINAL and row["state"] != "COMPLETED" for row in jobs.values()):
        return dict(result, status="terminal")
    return dict(result, status="waiting_for_complete_steps")


if __name__ == "__main__":
    base, event, left, right, accounting = sys.argv[1:]
    if event not in {"start", "timing"} or left == right:
        raise ValueError("Expected a G451 progress event and two distinct writers")
    record = status(Path(base), event, left, right, Path(accounting), datetime.now().astimezone())
    print(json.dumps(record, indent=2, allow_nan=False))
