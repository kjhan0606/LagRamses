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


def dependent_axes(frames):
    """List stellar frames in which deleting a single star can erase the axis."""
    if set(frames) != {"l12", "l13"} or any(set(f) != {"l", "q"} for f in frames.values()):
        raise ValueError("Missing stellar frame in the joint comparison")
    dependent = []
    for level in ("l12", "l13"):
        for model in ("l", "q"):
            frame = frames[level][model]
            stars = frame["stars"]
            check = frame["leave_one_out_spin"]
            defined, lost = check["defined_axes"], check["undefined_axes"]
            tilt = check["maximum_axis_change_deg"]
            if (any(type(n) is not int or n < 0 for n in (stars, defined, lost))
                    or stars < 2 or defined + lost != stars
                    or (stars == 2 and defined != 0)
                    or (defined == 0) != (tilt is None)
                    or (tilt is not None and not 0 <= tilt <= 180)):
                raise ValueError("Inconsistent stellar spin omission counts or angles")
            if lost:
                dependent.append([level, model])
    return dependent


def continuation_reason(joint):
    """Keep geometric support separate from an independently defined stellar axis."""
    status = joint["status"]
    clear = joint.get("projected_intervals_without_enclosed_coarse_cdm", 0)
    if status != "matched_support":
        if status not in NO_COMMON_MEASUREMENT or clear != 0:
            raise ValueError("The comparison did not establish lack of common support")
        return status
    spin = joint.get("stellar_spin", {})
    # Legacy reports never authorize additional evolution on a missing measurement.
    if "single_star_dependent_frames" not in spin:
        return None
    dependent = dependent_axes(spin["frames"])
    if spin["single_star_dependent_frames"] != dependent:
        raise ValueError("The stellar spin summary differs from the omission counts")
    if not dependent:
        return None
    clean = sum(bool(row["views"]) and row["no_coarse_cdm_enclosed"] for row in joint["intervals"])
    if type(clear) is not int or clear < 1 or clear != clean:
        raise ValueError("A spin follow-up requires a verified clean projected interval")
    return "stellar_axis_depends_on_one_star"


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
    reason = continuation_reason(joint)
    if (reason is None or joint["epoch"] != epoch
            or not math.isclose(joint["aexp"], EPOCHS[epoch], rel_tol=1e-11)):
        raise ValueError("Expected a completed comparison without common support or with a dependent stellar axis")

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
                native_revision=revision, reason=reason), evidence


if __name__ == "__main__":
    root, *args = sys.argv[1:]
    result, receipts = checked_resume(Path(root), *args)
    with Path("joint-resume.sha256").open("x") as output:
        for path, digest in receipts.items():
            print(f"{digest}  {path}", file=output)
    print(json.dumps(result, indent=2, allow_nan=False))
