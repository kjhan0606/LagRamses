"""Register the next native G451 plan after an unsupported joint comparison."""

import json
import math
from pathlib import Path
import re
import subprocess
import sys

from g451_first_rar_observer import STAGE, job_id, receipt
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


def planner_dependency(base, request, measurement):
    job, target = request["stopped_planner"], request["target"]
    name = f"rar-g451-l13-{target}-plan"
    live = subprocess.run(["squeue", "-h", "-j", job, "-o", "%i|%j|%T"],
                          capture_output=True, text=True)
    recorded = subprocess.check_output(
        ["sacct", "-XnP", "-j", job, "-o", "JobIDRaw,JobName%64,State,ExitCode"], text=True)
    if f"{job}|{name}|COMPLETED|0:0" in recorded.splitlines():
        planner = base / "analysis" / f"g451_l13_{target}_plan_{job}"
        marker, _ = receipt(planner, {})
        if marker == f"G451_L13_STELLAR_RAR_READY {request['epoch']}":
            return measurement
        # A verified planner with a different outcome must not be replaced here.
        return None
    states = ("PENDING", "RUNNING", "CONFIGURING", "COMPLETING")
    if live.returncode == 0 and any(f"{job}|{name}|{state}" in live.stdout.splitlines() for state in states):
        if not recorded.strip() or any(f"{job}|{name}|{state}|0:0" in recorded.splitlines() for state in states):
            return f"{measurement}:{job}"
    raise ValueError(f"Original planner {job} has no live or successful Slurm record")


def register_resume(base, directory, revision, measurement):
    if (not re.fullmatch(r"[a-f0-9]{40}", revision)
            or directory != base / "analysis" / f"g451_joint_measure_{job_id(measurement)}"):
        raise ValueError("Resume registration must run in the current measurement directory")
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


if __name__ == "__main__":
    base, revision, measurement = sys.argv[1:]
    result = register_resume(Path(base), Path.cwd(), revision, measurement)
    print(json.dumps(result, indent=2, allow_nan=False))
