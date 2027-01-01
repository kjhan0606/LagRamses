"""Find the G451 writers at a shared checkpoint."""

from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

from g451_l13_history import L12_AFTER_Z29, LATE_PREDECESSORS, l12_origin_epoch


PLANNERS = {
    "l12-registration": "g451_l12_z49_registration",
    "l12-z49": "g451_l12_z49_plan",
    "l12-z39-registration": "g451_ic_resolution_register-l12-z39",
    "l12-z39": "g451_l12_z39_plan",
    "l12-z29": "g451_l12_z29_plan",
    "l13-z71": "g451_l13_z71_plan",
    "l13-z59": "g451_l13_z59_plan",
    "l13-z49": "g451_l13_z49_plan",
    "l13-z39": "g451_l13_z39_plan",
    "l13-z39-mid": "g451_l13_z39-mid_plan",
    "l13-z39-pair": "g451_l13_z39_pair",
    "l13-z29": "g451_l13_z29_plan",
    "l13-z29-mid": "g451_l13_z29-mid_plan",
}
SUCCESSORS = {
    ("l12-registration", "G451_L12_Z49_PLANNER_SUBMITTED"): ("l12-z49", "planner.txt"),
    ("l12-z49", "G451_L12_Z49-PART_RUNS_SUBMITTED"): ("l12-z49", "z49-planner.txt"),
    ("l13-z71", "G451_L13_Z71-PART_RUNS_SUBMITTED"): ("l13-z71", "z71-planner.txt"),
    ("l13-z71", "G451_L13_Z71_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
    ("l13-z49", "G451_L13_Z49-PART_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
    ("l13-z49", "G451_L13_Z49_INTERMEDIATE_PLANNER_SUBMITTED"): ("l13-z59", "z59-planner.txt"),
    ("l13-z59", "G451_L13_Z59_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
    ("l12-z39-registration", "G451_L12_Z39_FOLLOWS_Z49_PLANNER"): ("l12-z39-registration", "analysis_job.txt"),
    ("l12-z39-registration", "G451_L12_Z39_PLANNER_SUBMITTED"): ("l12-z39", "analysis_job.txt"),
    ("l12-z39", "G451_L12_Z39-PART_RUNS_SUBMITTED"): ("l12-z39", "z39-planner.txt"),
    ("l13-z49", "G451_L13_Z49_RUNS_SUBMITTED"): ("l13-z39", "z39-planner.txt"),
    ("l13-z39", "G451_L13_Z39-PART_RUNS_SUBMITTED"): ("l13-z39", "z39-planner.txt"),
    ("l13-z39", "G451_L13_Z39_INTERMEDIATE_PLANNER_SUBMITTED"): ("l13-z39-mid", "z39-mid-planner.txt"),
    ("l13-z39-mid", "G451_L13_Z39-MID_RUNS_SUBMITTED"): ("l13-z39", "z39-planner.txt"),
    ("l12-z29", "G451_L12_Z29-PART_RUNS_SUBMITTED"): ("l12-z29", "z29-planner.txt"),
    ("l13-z39", "G451_L13_Z39_RUNS_SUBMITTED"): ("l13-z39-pair", "z39-analysis.txt"),
    ("l13-z39-pair", "G451_L13_Z39_PAIR_VERIFIED"): ("l13-z29", "z29-planner.txt"),
    ("l13-z29", "G451_L13_Z29-PART_RUNS_SUBMITTED"): ("l13-z29", "z29-planner.txt"),
    ("l13-z29", "G451_L13_Z29_INTERMEDIATE_PLANNER_SUBMITTED"): ("l13-z29-mid", "z29-mid-planner.txt"),
    ("l13-z29-mid", "G451_L13_Z29-MID_RUNS_SUBMITTED"): ("l13-z29", "z29-planner.txt"),
}
for epoch in L12_AFTER_Z29:
    phase = epoch.upper()
    PLANNERS.update({f"l12-{epoch}": f"g451_l12_{epoch}_plan",
                     f"l13-{epoch}": f"g451_l13_{epoch}_plan",
                     f"l13-{epoch}-mid": f"g451_l13_{epoch}-mid_plan"})
    SUCCESSORS.update({
        (f"l12-{epoch}", f"G451_L12_{phase}-PART_RUNS_SUBMITTED"): (f"l12-{epoch}", f"{epoch}-planner.txt"),
        (f"l13-{epoch}", f"G451_L13_{phase}-PART_RUNS_SUBMITTED"): (f"l13-{epoch}", f"{epoch}-planner.txt"),
        (f"l13-{epoch}", f"G451_L13_{phase}_INTERMEDIATE_PLANNER_SUBMITTED"):
            (f"l13-{epoch}-mid", f"{epoch}-mid-planner.txt"),
        (f"l13-{epoch}-mid", f"G451_L13_{phase}-MID_RUNS_SUBMITTED"):
            (f"l13-{epoch}", f"{epoch}-planner.txt"),
    })
JOB = re.compile(r"[1-9][0-9]*")


@dataclass(frozen=True)
class Branch:
    kind: str
    job: str
    state: str
    writers: tuple = ()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(directory):
    subprocess.run(["sha256sum", "--strict", "--status", "-c", "artifacts.sha256"],
                   cwd=directory, check=True)


def initial_receipts(base, stage):
    staged = base / "initial_conditions" / f"g451_reader_inputs_{stage}"
    complete = staged / "COMPLETE"
    if (staged / "FAILED").exists() or complete.read_text().strip() != "G451_PAIRED_READER_INPUTS_VERIFIED":
        raise ValueError(f"Unverified initial conditions in {staged}")
    verify(staged)
    manifest = staged / "artifacts.sha256"
    return f"{digest(manifest)}  {manifest}", [manifest, complete]


def resolve(analysis, kind, job, stage_record, visited, receipts, target):
    """Read completed planners until a writer pair or an outstanding successor."""
    while True:
        if kind not in PLANNERS or not JOB.fullmatch(job) or job in visited:
            raise ValueError(f"Invalid or repeated G451 planner {kind} {job}")
        visited.add(job)
        planner = analysis / f"{PLANNERS[kind]}_{job}"
        complete = planner / "COMPLETE"
        if (planner / "FAILED").exists():
            raise ValueError(f"G451 planner failed in {planner}")
        if not complete.is_file():
            raise ValueError(f"Expected the completed G451 planner in {planner}")
        verify(planner)
        manifest = planner / "artifacts.sha256"
        products = {line.split(maxsplit=1)[1] for line in manifest.read_text().splitlines()}
        if "parents.sha256" not in products or stage_record not in (planner / "parents.sha256").read_text().splitlines():
            raise ValueError(f"Different initial-condition stage in {planner}")
        receipts.extend((manifest, complete))

        marker = complete.read_text().strip()
        level, phase = kind.upper().split("-", 1)
        prefix = f"G451_{level}_{phase}"
        resource, evidence = {
            "l12-registration": ("G451_L12_Z49_AWAITS_Z71_OUTPUTS", "plan.json"),
            "l12-z39-registration": ("G451_IC_RESOLUTION_AWAITS_Z49_OUTPUTS", "z49-registration.json"),
        }.get(kind, (f"{prefix}_RESOURCE_REVIEW", "plan.json"))
        if marker == resource and evidence in products:
            return Branch(kind, job, "resource_review")
        previous = LATE_PREDECESSORS.get(kind.removeprefix("l13-")) if level == "L13" else None
        if previous and marker == f"G451_L13_STELLAR_RAR_READY {previous}":
            if "acceleration_coverage.txt" not in products:
                raise ValueError(f"Missing G451 acceleration decision in {planner}")
            if (planner / "acceleration_coverage.txt").read_text().strip() != "outward_low_acceleration":
                raise ValueError(f"Unverified G451 stop decision in {planner}")
            return Branch(kind, job, "earlier_science_epoch")
        if kind in (f"l12-{target}", f"l13-{target}") and marker == f"{prefix}_RUNS_SUBMITTED" and "children.txt" in products:
            rows = (planner / "children.txt").read_text().splitlines()
            if len(rows) == 2 and all(re.fullmatch(fr"{model} {JOB.pattern}", row)
                                      for model, row in zip("lq", rows, strict=True)):
                return Branch(kind, job, "ready", tuple(row.split()[1] for row in rows))
            raise ValueError(f"Expected one writer for each G451 model in {planner}")

        successor = SUCCESSORS.get((kind, marker))
        if successor is None or successor[1] not in products:
            raise ValueError(f"Missing verified {target} continuation for {kind} in {planner}: {marker}")
        kind, pointer = successor
        job = (planner / pointer).read_text().strip()
        if not JOB.fullmatch(job) or job in visited:
            raise ValueError(f"Invalid or repeated G451 successor in {planner}: {job}")
        destination = analysis / f"{PLANNERS[kind]}_{job}"
        if (destination / "FAILED").exists():
            raise ValueError(f"G451 successor failed in {destination}")
        if not (destination / "COMPLETE").is_file():
            visited.add(job)
            return Branch(kind, job, "waiting")


def registration(base, own_job, stage, low_kind, low_job, high_kind=None, high_job=None, *, target="z49"):
    low_phases = {
        "z49": ("l12-registration", "l12-z49"),
        "z39": ("l12-z39-registration", "l12-z39"),
        "z29": ("l12-z39-registration", "l12-z39", "l12-z29"),
    }
    low_target = target
    if target in L12_AFTER_Z29:
        if not low_kind.startswith("l12-"):
            raise ValueError(f"Unexpected G451 L12 comparison source {low_kind}")
        if low_kind != f"l12-{target}":
            low_target = l12_origin_epoch(target, low_kind.removeprefix("l12-"))
    elif low_kind not in low_phases.get(target, ()):
        raise ValueError(f"Unexpected G451 L12 {target} job or phase")
    elif target == "z29" and low_kind != "l12-z29":
        low_target = "z39"
    high_phases = ("l13-z71", "l13-z59", "l13-z49")
    if target != "z49":
        high_phases += ("l13-z39", "l13-z39-mid")
    if target == "z29":
        high_phases += ("l13-z39-pair", "l13-z29", "l13-z29-mid")
    if target in L12_AFTER_Z29:
        high_phases = (f"l13-{target}", f"l13-{target}-mid")
    selected = [(low_kind, low_job, low_target)]
    if high_kind is not None:
        if high_kind not in high_phases or not high_job:
            raise ValueError(f"Unexpected G451 L13 {target} job or phase")
        selected.append((high_kind, high_job, target))
    if (not all(JOB.fullmatch(i) for i in (own_job, stage, *(job for _, job, _ in selected)))
            or (high_kind is None and (high_job is not None or target != "z49"))):
        raise ValueError(f"Unexpected G451 {target} job or phase")

    stage_record, receipts = initial_receipts(base, stage)
    visited = {own_job, stage}
    branches = tuple(resolve(base / "analysis", kind, job, stage_record, visited, receipts, goal)
                     for kind, job, goal in selected)

    writers = [writer for branch in branches for writer in branch.writers]
    if len(set(writers)) != len(writers) or visited.intersection(writers):
        raise ValueError("The G451 planners refer to repeated writer jobs")
    if any(branch.state == "earlier_science_epoch" for branch in branches):
        action = ["earlier-science-epoch"]
    elif any(branch.state == "resource_review" for branch in branches):
        action = ["resource-review"]
    else:
        waiting = [branch.job for branch in branches if branch.state == "waiting"]
        if waiting:
            resume = [field for branch in branches for field in (branch.kind, branch.job)]
            action = ["follow", *resume, *waiting]
        elif len(branches) == 1:
            action = ["advance", branches[0].job, *writers]
        elif low_target != target:
            low, high = branches
            action = ["advance-resolution", low.job, *low.writers, high.job]
        else:
            action = ["compare", *writers]
    return action, branches, receipts


def main(base, target, *args):
    action, branches, receipts = registration(Path(base), *args, target=target)
    Path("parents.sha256").write_text("".join(f"{digest(p)}  {p}\n" for p in receipts))
    report = {label: asdict(branch) for label, branch in zip(("l12", "l13"), branches)}
    Path("z49-registration.json").write_text(json.dumps(dict(action=action[0], **report), indent=2) + "\n")
    print(*action)


if __name__ == "__main__":
    main(*sys.argv[1:])
