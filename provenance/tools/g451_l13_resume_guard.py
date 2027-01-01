"""Verify a restart after the first L13 candidate fails the L12/L13 comparison."""

import json
import math
from pathlib import Path
import re
import sys

from g451_first_rar_observer import EARLY_EPOCHS, STAGE, job_id, receipt, require_parent, resolve_first
from g451_l13_history import EPOCHS, LATE_SUCCESSORS


NO_COMMON_MEASUREMENT = {
    "unverified_stellar_match",
    "no_four_way_low_acceleration_interval",
    "no_shared_projected_inclination",
    "coarse_cdm_inside_outer_radius",
}


def checked_resume(base, stage, target, lcdm, qumond, pair_job, measurement_job):
    if (stage != STAGE
            or len({job_id(job) for job in (stage, lcdm, qumond, pair_job, measurement_job)}) != 5):
        raise ValueError("Invalid G451 restart jobs")

    analysis = base / "analysis"
    evidence = {}
    measurement = analysis / f"g451_joint_measure_{measurement_job}"
    _, product = receipt(measurement, evidence, "G451_JOINT_RAR_VERIFIED measure ready")
    observed = product("observed.json")
    record = json.loads(observed)
    joint = json.loads(product("joint.json"))
    if observed != product("verified.json") or record["status"] != "ready" or record["stage"] != stage:
        raise ValueError("The joint comparison did not verify the restart inputs")

    epoch = record["epoch"]
    successor = LATE_SUCCESSORS.get(epoch)
    if (successor is None or target.removesuffix("-mid") != successor
            or record["pair_job"] != pair_job or record["writers"]["l13"] != {"l": lcdm, "q": qumond}):
        raise ValueError("The restart must advance the measured L13 writer pair by one interval")
    if (joint["status"] not in NO_COMMON_MEASUREMENT or joint["epoch"] != epoch
            or not math.isclose(joint["aexp"], EPOCHS[epoch], rel_tol=1e-11)
            or joint.get("projected_intervals_without_enclosed_coarse_cdm", 0) != 0):
        raise ValueError("Only a completed comparison without common support can authorize a restart")

    root, *fixed = product("registrations.txt").splitlines()
    if record != resolve_first(base, root, dict(zip(EARLY_EPOCHS, fixed, strict=True))):
        raise ValueError("The joint comparison no longer matches its registered inputs")

    pair = analysis / f"g451_l13_{epoch}_pair_{pair_job}"
    projection = analysis / f"g451_l13_{epoch}_projected_{job_id(record['projected_job'])}"
    _, native = receipt(pair, evidence, f"G451_L13_{epoch.upper()}_PAIR_VERIFIED")
    _, projected = receipt(projection, evidence, f"G451_L13_{epoch.upper()}_PROJECTED_VERIFIED")
    stop_job = job_id(native(f"{successor}-planner.txt").strip())
    if stop_job in {stage, lcdm, qumond, pair_job, measurement_job, record["projected_job"]}:
        raise ValueError("Repeated G451 planner job")
    stopped = analysis / f"g451_l13_{successor}_plan_{stop_job}"
    _, previous = receipt(stopped, evidence, f"G451_L13_STELLAR_RAR_READY {epoch}")
    parents = previous("parents.sha256")
    for directory in (pair, projection):
        require_parent(parents, directory / "artifacts.sha256", evidence)
    revision = previous("revision.txt").strip()
    if (not re.fullmatch("[a-f0-9]{40}", revision) or native("revision.txt").strip() != revision
            or projected("revision.txt").strip() != revision
            or previous("rotation_review.json") != native("rotation_review.json")
            or previous("equal_acceleration.json") != projected("equal_acceleration.json")
            or previous("acceleration_coverage.txt").strip() != "outward_low_acceleration"):
        raise ValueError("The original planner did not stop on these L13 profiles")

    return dict(epoch=epoch, target=target, measurement_job=measurement_job, stopped_planner=stop_job,
                native_revision=revision, reason=joint["status"]), evidence


if __name__ == "__main__":
    root, *args = sys.argv[1:]
    result, receipts = checked_resume(Path(root), *args)
    with Path("joint-resume.sha256").open("x") as output:
        for path, digest in receipts.items():
            print(f"{digest}  {path}", file=output)
    print(json.dumps(result, indent=2, allow_nan=False))
