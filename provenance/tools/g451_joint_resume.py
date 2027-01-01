"""Register the next native G451 plan after an unsupported joint comparison."""

import json
import math
from pathlib import Path
import re
import subprocess
import sys

from g451_first_rar_observer import EARLY_EPOCHS, STAGE, job_id, receipt, resolve_first
from g451_l13_history import EPOCHS, LATE_SUCCESSORS
from g451_l13_resume_guard import NO_COMMON_MEASUREMENT


def continuation_request(base, observed, joint, measurement):
    epoch = observed["epoch"]
    if (observed["status"] != "ready" or observed["stage"] != STAGE or joint["epoch"] != epoch
            or not math.isclose(joint["aexp"], EPOCHS[epoch], rel_tol=1e-11)):
        raise ValueError("Different epoch or inputs in the joint comparison")
    reason = joint["status"]
    if reason == "matched_support":
        return dict(status="common_interval", epoch=epoch)
    if reason not in NO_COMMON_MEASUREMENT or joint.get("projected_intervals_without_enclosed_coarse_cdm", 0):
        raise ValueError("The comparison did not establish lack of common support")

    target = LATE_SUCCESSORS.get(epoch)
    if target is None:
        # The z49 writer already registers z39 independently. z0 ends the series.
        return dict(status="existing_z39_plan" if epoch == "z49" else "last_epoch",
                    epoch=epoch, reason=reason)
    lcdm, qumond = (job_id(observed["writers"]["l13"][m]) for m in "lq")
    pair_job = job_id(observed["pair_job"])
    projection = job_id(observed["projected_job"])
    pair = base / "analysis" / f"g451_l13_{epoch}_pair_{pair_job}"
    _, product = receipt(pair, {}, f"G451_L13_{epoch.upper()}_PAIR_VERIFIED")
    stopped = job_id(product(f"{target}-planner.txt").strip())
    if len({STAGE, lcdm, qumond, pair_job, projection, stopped, job_id(measurement)}) != 7:
        raise ValueError("Repeated G451 job in the continuation request")
    return dict(status="requested", epoch=epoch, reason=reason, target=target, stopped_planner=stopped,
                restart_arguments=[f"plan-{target}", STAGE, lcdm, qumond, pair_job, measurement])


def scheduler_state(job, name):
    live = subprocess.run(["squeue", "-h", "-j", job, "-o", "%i|%j|%T"],
                          capture_output=True, text=True)
    recorded = subprocess.check_output(
        ["sacct", "-XnP", "-j", job, "-o", "JobIDRaw,JobName%64,State,ExitCode"], text=True)
    if f"{job}|{name}|COMPLETED|0:0" in recorded.splitlines():
        return "completed"
    states = ("PENDING", "RUNNING", "CONFIGURING", "COMPLETING")
    if live.returncode == 0 and any(f"{job}|{name}|{state}" in live.stdout.splitlines() for state in states):
        if not recorded.strip() or any(f"{job}|{name}|{state}|0:0" in recorded.splitlines() for state in states):
            return "live"
    raise ValueError(f"Planner {job} has no live or successful Slurm record")


def planner_dependency(base, request, measurement):
    job, target = request["stopped_planner"], request["target"]
    if scheduler_state(job, f"rar-g451-l13-{target}-plan") == "live":
        return f"{measurement}:{job}"
    planner = base / "analysis" / f"g451_l13_{target}_plan_{job}"
    marker, _ = receipt(planner, {})
    if marker == f"G451_L13_STELLAR_RAR_READY {request['epoch']}":
        return measurement
    return None


def check_registration_directory(base, directory, revision, measurement):
    if (not re.fullmatch(r"[a-f0-9]{40}", revision)
            or directory != base / "analysis" / f"g451_joint_measure_{job_id(measurement)}"):
        raise ValueError("Resume registration must run in the current measurement directory")


def register_resume(base, directory, revision, measurement):
    check_registration_directory(base, directory, revision, measurement)
    observed = (directory / "observed.json").read_bytes()
    if observed != (directory / "verified.json").read_bytes():
        raise ValueError("The joint measurement inputs changed")
    request = continuation_request(base, json.loads(observed), json.loads((directory / "joint.json").read_bytes()),
                                   measurement)
    if request["status"] != "requested":
        return request

    dependencies = planner_dependency(base, request, measurement)
    if dependencies is None:
        return dict(request, status="original_planner_did_not_pause")
    target = request["target"]
    script = directory / "restart.sbatch"
    if not script.is_file():
        raise ValueError("Missing staged G451 restart script")
    options = ["--no-requeue", "--kill-on-invalid-dep=yes", f"--dependency=afterok:{dependencies}",
               f"--job-name=rar-g451-l13-{target}-plan", "--partition=normal,normal1,normal2",
               "--ntasks=1", "--cpus-per-task=1", "--mem-per-cpu=4G", "--time=00:20:00", "--nice=100",
               f"--chdir={directory}", str(script), revision, *request["restart_arguments"]]
    preflight = subprocess.run(["sbatch", "--test-only", *options], capture_output=True, text=True)
    if preflight.returncode:
        raise RuntimeError(f"Restart submission preflight failed: {preflight.stdout}{preflight.stderr}")

    claim = base / "analysis" / f"g451_joint_resume_registration_{request['stopped_planner']}"
    try:
        claim.mkdir()
    except FileExistsError:
        return dict(request, status="already_claimed", claim=str(claim))
    # Keep this receipt if submission is ambiguous. A second attempt could launch a duplicate pair.
    (claim / "request.json").write_text(json.dumps(options, indent=2) + "\n")
    result = subprocess.run(["sbatch", "--parsable", *options], capture_output=True, text=True)
    (claim / "submission.txt").write_text(result.stdout + result.stderr)
    result.check_returncode()
    job = job_id(result.stdout.strip().split(";", 1)[0])
    (claim / "planner.txt").write_text(job + "\n")
    return dict(request, status="registered", job=job, dependency=dependencies,
                claim=str(claim), preflight=preflight.stdout + preflight.stderr)


def register_followup(base, directory, revision, measurement):
    check_registration_directory(base, directory, revision, measurement)
    restart = json.loads((directory / "resume-registration.json").read_bytes())
    if restart["status"] not in ("existing_z39_plan", "registered", "original_planner_did_not_pause"):
        return dict(status="no_followup", restart_status=restart["status"])
    root, *early = (directory / "registrations.txt").read_text().splitlines()
    fixed = dict(zip(EARLY_EPOCHS, early, strict=True))
    observed = json.loads((directory / "verified.json").read_bytes())
    verified = resolve_first(base, root, fixed, include_plans=True)
    plans = verified.pop("plans", None)
    if not plans or observed != verified or restart["epoch"] != observed["epoch"]:
        raise ValueError("The follow-up must use the verified measured writer pair")

    if restart["status"] == "existing_z39_plan":
        plan = base / "analysis" / f"g451_l13_z49_plan_{plans['l13']}"
        _, product = receipt(plan, {}, "G451_L13_Z49_RUNS_SUBMITTED")
        writers = [f"{m} {observed['writers']['l13'][m]}" for m in "lq"]
        if product("children.txt").splitlines() != writers:
            raise ValueError("The z49 planner names different high-resolution writers")
        target, high = "z39", job_id(product("z39-planner.txt").strip())
        # The independent z39 planner also feeds the pre-registered z29
        # comparison unless it stops for a usable z39 projection.
        low_kind, low = "l12-z29-comparison", fixed["z29"]
    else:
        target = LATE_SUCCESSORS[observed["epoch"]]
        if restart["target"] != target:
            raise ValueError("The follow-up must advance by one native interval")
        high = job_id(restart["job"] if restart["status"] == "registered" else restart["stopped_planner"])
        low_kind, low = f"l12-{observed['epoch']}", plans["l12"]

    parents = [job_id(measurement)]
    if scheduler_state(high, f"rar-g451-l13-{target}-plan") == "live":
        parents.append(high)
    resolution, wrapper = directory / "resolution.sbatch", directory / "job.sbatch"
    if not resolution.is_file() or not wrapper.is_file():
        raise ValueError("Missing staged G451 comparison scripts")
    claim = base / "analysis" / f"g451_joint_follow_{observed['comparison_job']}_{high}"
    try:
        claim.mkdir()
    except FileExistsError:
        return dict(status="already_claimed", claim=str(claim))
    options = ["--no-requeue", "--kill-on-invalid-dep=yes", "--partition=normal,normal1,normal2",
               "--ntasks=1", "--cpus-per-task=1", "--mem=2G", "--time=00:10:00", "--nice=100", f"--chdir={directory}"]

    def submit(label, arguments):
        (claim / f"{label}.json").write_text(json.dumps(arguments, indent=2) + "\n")
        with (claim / f"{label}.preflight").open("x") as log:
            subprocess.run(["sbatch", "--test-only", *arguments], check=True, stdout=log, stderr=subprocess.STDOUT)
        result = subprocess.run(["sbatch", "--parsable", *arguments], capture_output=True, text=True)
        (claim / f"{label}.submission").write_text(result.stdout + result.stderr)
        result.check_returncode()
        child = job_id(result.stdout.strip().split(";", 1)[0])
        (claim / f"{label}.job").write_text(child + "\n")
        return child

    registrar = submit("registrar", [*options, "--job-name=rar-g451-ic-resolution-first-rar",
                       f"--dependency=afterok:{':'.join(parents)}", str(resolution),
                       revision, "register-first-rar", STAGE, high, low, target, low_kind])
    observer = submit("observer", [*options, "--job-name=rar-g451-joint-wait",
                      f"--dependency=afterok:{registrar}", str(wrapper), revision, "wait",
                      registrar, registrar, *early])
    return dict(status="registered", epoch=target, high_planner=high, low_plan=low,
                low_kind=low_kind, registrar=registrar, observer=observer, claim=str(claim))


if __name__ == "__main__":
    action, base, revision, measurement = sys.argv[1:]
    handler = {"resume": register_resume, "follow": register_followup}[action]
    result = handler(Path(base), Path.cwd(), revision, measurement)
    print(json.dumps(result, indent=2, allow_nan=False))
