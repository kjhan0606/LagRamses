"""Size the first matched G451 L13 outputs and reuse an early LCDM launch."""
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

from g451_resources import read_accounting
from zoom_epoch import estimated_checkpoint_bytes

BASE = Path("/gpfs/kjhan/RAR_QUMOND")
RUNS = BASE / "runs"
L12 = {"l": ("1801736", "1801900", 8), "q": ("1801737", "1801899", 16)}
L13 = {"l": (32, 16), "q": (64, 24)}
MAX_HOURS = 46


def l13_layout(capacity, model):
    ranks, rank_gib = L13[model]
    recovery = capacity.get("fixed_capacity_recovery")
    if recovery is not None:
        rank_gib = recovery["rank_gib"][model]
        if not isinstance(rank_gib, int) or not L13[model][1] <= rank_gib <= 31:
            raise ValueError("Invalid retry memory allocation")
    return ranks, rank_gib
GIB = 1024**3


def load(path):
    return json.loads(path.read_text())


def first_step_a(path, model):
    event = {"l": "after_cooling", "q": "after_native_birth"}[model]
    stamp = re.compile(r"RAR_GLOBAL_INVENTORY_V1\s*" + event + r"\s+0\s+(\S+)")
    with path.open() as source:
        endpoints = [float(match[1]) for line in source if (match := stamp.search(line))]
    if len(endpoints) != 1 or not .01 < endpoints[0] < .02:
        raise ValueError(f"Invalid first coarse-step scale factor in {path}")
    return endpoints[0]


def mpi_accounting(table, job, ranks):
    allocation, run = table[job], table[job + ".0"]
    if any(row["State"] != "COMPLETED" or row["ExitCode"] != "0:0"
           or int(row["AllocCPUS"]) != ranks for row in (allocation, run)):
        raise ValueError("Incomplete MPI job or unexpected allocation " + job)
    memory = run["MaxRSS"].removesuffix("K")
    if run["NTasks"] != str(ranks) or not run["MaxRSS"].endswith("K") or not memory.isdecimal():
        raise ValueError("Unavailable per-rank memory measurement " + job)
    elapsed = int(run["ElapsedRaw"])
    if elapsed <= 0 or int(memory) <= 0:
        raise ValueError("Empty MPI accounting " + job)
    return dict(elapsed_s=elapsed, peak_rank_gib=int(memory) / 1024**2)


def first_step_timing(path, allocated_seconds):
    """Separate the measured coarse update from one-time reader and mesh work."""
    text = path.read_text()
    startup, = re.findall(r"(?m)^\s*Time elapsed since startup:\s*([\d.Ee+-]+)\s*$", text)
    update, = re.findall(r"(?m)^\s*Time elapsed since last coarse step:\s*([\d.]+)\s+s\b", text)
    startup, update = float(startup), float(update)
    if not (startup > 0 and update > 0 and startup + update <= allocated_seconds + 1):
        raise ValueError(f"Coarse-step and initial timings disagree with MPI accounting in {path}")
    return dict(startup_s=startup, coarse_step_s=update,
                one_time_s=max(startup, allocated_seconds - update))


def estimate(early, later, prior, new, target, archive_steps, archive_epoch_s):
    """Scale L12 integration by the measured coarse steps and charge startup once."""
    if not (.01 < early < target < 1 and .01 < later < target and archive_steps > 0):
        raise ValueError("The first steps must precede the common epoch")
    step_ratio = math.log(early / .01) / math.log(later / .01)
    steps = math.ceil(archive_steps * step_ratio)
    time_ratio = new["coarse_step_s"] / prior["coarse_step_s"]
    elapsed = archive_epoch_s * step_ratio * time_ratio + new["one_time_s"]
    return dict(estimated_steps=steps, estimated_hours=elapsed / 3600,
                requested_hours=max(1, math.ceil(1.5 * elapsed / 3600)),
                l12_first_step=prior)


def sizing(model, job, table):
    l12_first, l12_epoch, old_ranks = L12[model]
    older = RUNS / f"g451_first_{model}_{l12_first}"
    current = RUNS / f"g451_first_{model}_{job}"
    ranks, rank_gib = l13_layout(load(current / "capacity.json"), model)
    archived = RUNS / f"g451_epoch_{model}_{l12_epoch}"
    target = load(archived / "summary.json")
    initial = load(current / "summary.json")
    first = first_step_a(current / "rank_0.log", model)
    if (initial["finest_ic_level"] != 13 or initial["model"] != model
            or not math.isclose(first, initial["final_aexp"], rel_tol=1e-12)):
        raise ValueError("L13 first-step inventory disagrees with the log")
    prior = mpi_accounting(table, l12_first, old_ranks)
    recent = mpi_accounting(table, job, ranks)
    interval = mpi_accounting(table, l12_epoch, old_ranks)
    prior.update(first_step_timing(older / "rank_0.log", prior["elapsed_s"]))
    recent.update(first_step_timing(current / "rank_0.log", recent["elapsed_s"]))
    projected = estimate(first_step_a(older / "rank_0.log", model), first,
                         prior, recent, target["aexp"], target["step"], interval["elapsed_s"])
    reference_data = archived / "output_00001/data_00001.h5"
    if reference_data.stat().st_size != target["checkpoint_bytes"] or reference_data.is_symlink():
        raise ValueError("Archived checkpoint size or identity changed")
    baseline = load(BASE / f"analysis/zoom_first_mass_1801836/{model}.json")
    size = estimated_checkpoint_bytes(initial, baseline, model, target["checkpoint_bytes"])
    return dict(**projected, first_step=recent, model=model, aout=target["aexp"],
                estimated_dump_bytes=size, dumps=1, backups=0,
                requested_ranks=ranks, requested_rank_gib=rank_gib,
                requested_node_gib=16 * rank_gib,
                passes_memory=1.25 * recent["peak_rank_gib"] <= rank_gib,
                passes_time=projected["requested_hours"] <= MAX_HOURS
                and 1.25 * projected["estimated_steps"] <= 1024)


def reusable_lcdm(revision, stage, left, launch, plan):
    prior = BASE / "analysis" / f"g451_l13_continue_{launch}"
    if (prior / "COMPLETE").read_text().strip() == "G451_L13_LCDM_EPOCH_RESOURCE_REVIEW":
        return None
    rows = [json.loads(line) for line in (prior / "children.jsonl").read_text().splitlines()]
    row, = rows
    expected = [str(prior / "g451_first_step.sbatch"), revision, "l", "g451", stage, "l13_epoch", left, "0"]
    if (row["model"] != "l" or not re.fullmatch(r"[1-9]\d*", row["job"])
            or row["command"][-8:] != expected or load(prior / "plan.json")["models"] != {"l": plan}):
        raise ValueError("The early LCDM launch differs from the matched plan")
    accounting = subprocess.check_output(
        ["sacct", "-nPX", "-j", row["job"], "-o", "JobIDRaw,State,ExitCode,SubmitLine%2048"], text=True,
    ).strip()
    job, state, exit_code, args = accounting.split("|", 3)
    if (job != row["job"] or shlex.split(args) != row["command"]
            or state not in {"PENDING", "CONFIGURING", "RUNNING", "COMPLETING", "COMPLETED"}
            or (state == "COMPLETED" and exit_code != "0:0")):
        raise ValueError("The early LCDM launch needs inspection before forming the pair")
    Path("reused_lcdm.psv").write_text(accounting + "\n")
    return row


def submit(revision, owner, stage, first_jobs, plans, *, reused=None):
    job_names = {m: f"rar-g451-l13-epoch-{m}" for m in L13}
    active = subprocess.check_output(
        ["squeue", "-h", "-u", os.environ["USER"], "-n", ",".join(job_names.values()), "-o", "%i"],
        text=True,
    )
    expected_active = {reused["job"]} if reused is not None else set()
    if set(active.split()) - expected_active:
        raise ValueError("G451 L13 checkpoint jobs already in the queue")
    script = Path.cwd() / "g451_first_step.sbatch"
    env = {key: value for key, value in os.environ.items()
           if not key.startswith(("SLURM_", "SLURMD_", "SBATCH_"))}
    commands = {}
    for model, plan in plans.items():
        if model == "l" and reused is not None:
            continue
        commands[model] = [
            "--partition=normal,normal1,normal2", "--no-requeue",
            "--kill-on-invalid-dep=yes", f"--dependency=afterok:{owner}",
            f"--job-name={job_names[model]}", f'--ntasks={plan["requested_ranks"]}',
            f'--mem={plan["requested_node_gib"]}G', f'--time={plan["requested_hours"]:02d}:00:00',
            str(script), revision, model, "g451", stage, "l13_epoch", first_jobs["l"], first_jobs["q"],
        ]
    for model, options in commands.items():
        with open(f"scheduler_{model}.txt", "x") as log:
            subprocess.run(["sbatch", "--test-only", *options], env=env, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
    suffix = "lcdm_from" if first_jobs["q"] == "0" else "from"
    claim = BASE / "analysis" / f"g451_l13_epoch_{suffix}_{stage}"
    claim.mkdir()
    (claim / "owner").write_text(owner + "\n")
    jobs = {}
    if reused is not None:
        (claim / "children.jsonl").write_text(json.dumps(reused) + "\n")
        jobs["l"] = reused["job"]
    for model, options in commands.items():
        command = ["sbatch", "--parsable", *options]
        job = subprocess.check_output(command, text=True, env=env).strip().split(";")[0]
        if not re.fullmatch(r"[1-9]\d*", job) or job in jobs.values():
            raise ValueError("Invalid Slurm job id " + job)
        with (claim / "children.jsonl").open("a") as stream:
            stream.write(json.dumps(dict(job=job, model=model, command=command)) + "\n")
        stored = subprocess.check_output(["scontrol", "write", "batch_script", job, "-"])
        if stored != script.read_bytes():
            raise ValueError(f"Slurm stored unexpected script for G451 {model} job {job}")
        jobs[model] = job
    shutil.copyfile(claim / "children.jsonl", "children.jsonl")
    return jobs


def main(revision, stage, left, right, early=None):
    first_jobs = {"l": left, "q": right}
    table = read_accounting("accounting.psv")
    plans = {model: sizing(model, job, table) for model, job in first_jobs.items() if job != "0"}
    if right != "0" and not math.isclose(plans["l"]["aout"], plans["q"]["aout"], rel_tol=1e-12):
        raise ValueError("Archived output clocks differ")
    free = shutil.disk_usage(RUNS).free
    required = 2 * sum(row["estimated_dump_bytes"] for row in plans.values()) + 8 * GIB
    ready = free > required and all(row["passes_memory"] and row["passes_time"] for row in plans.values())
    reused = reusable_lcdm(revision, stage, left, early, plans["l"]) if early is not None else None
    report = dict(ready=ready, models=plans, free_bytes=free, required_free_bytes=required,
                  reused_lcdm=None if reused is None else reused["job"])
    Path("plan.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, allow_nan=False), flush=True)
    if ready:
        jobs = submit(revision, os.environ["SLURM_JOB_ID"], stage, first_jobs, plans, reused=reused)
        print(json.dumps(jobs), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
