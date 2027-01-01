"""Find the writers of the four G451 redshift-49 checkpoints."""

from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


PLANNERS = {
    "l12-registration": "g451_l12_z49_registration",
    "l12-z49": "g451_l12_z49_plan",
    "l13-z71": "g451_l13_z71_plan",
    "l13-z59": "g451_l13_z59_plan",
    "l13-z49": "g451_l13_z49_plan",
}
SUCCESSORS = {
    ("l12-registration", "G451_L12_Z49_PLANNER_SUBMITTED"): ("l12-z49", "planner.txt"),
    ("l12-z49", "G451_L12_Z49-PART_RUNS_SUBMITTED"): ("l12-z49", "z49-planner.txt"),
    ("l13-z71", "G451_L13_Z71-PART_RUNS_SUBMITTED"): ("l13-z71", "z71-planner.txt"),
    ("l13-z71", "G451_L13_Z71_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
    ("l13-z49", "G451_L13_Z49-PART_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
    ("l13-z49", "G451_L13_Z49_INTERMEDIATE_PLANNER_SUBMITTED"): ("l13-z59", "z59-planner.txt"),
    ("l13-z59", "G451_L13_Z59_RUNS_SUBMITTED"): ("l13-z49", "z49-planner.txt"),
}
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


def resolve(analysis, kind, job, stage_record, visited, receipts):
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
        if kind == "l12-registration":
            prefix, resource = "G451_L12_Z49", "G451_L12_Z49_AWAITS_Z71_OUTPUTS"
        else:
            prefix = f"G451_{kind.upper().replace('-', '_')}"
            resource = f"{prefix}_RESOURCE_REVIEW"
        if marker == resource and "plan.json" in products:
            return Branch(kind, job, "resource_review")
        if kind in ("l12-z49", "l13-z49") and marker == f"{prefix}_RUNS_SUBMITTED" and "children.txt" in products:
            rows = (planner / "children.txt").read_text().splitlines()
            if len(rows) == 2 and all(re.fullmatch(fr"{model} {JOB.pattern}", row)
                                      for model, row in zip("lq", rows, strict=True)):
                return Branch(kind, job, "ready", tuple(row.split()[1] for row in rows))
            raise ValueError(f"Expected one writer for each G451 model in {planner}")

        successor = SUCCESSORS.get((kind, marker))
        if successor is None or successor[1] not in products:
            raise ValueError(f"Missing verified z49 continuation for {kind} in {planner}: {marker}")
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


def registration(base, own_job, stage, low_kind, low_job, high_kind, high_job):
    if (not all(JOB.fullmatch(i) for i in (own_job, stage, low_job, high_job))
            or low_kind not in ("l12-registration", "l12-z49")
            or high_kind not in ("l13-z71", "l13-z59", "l13-z49")):
        raise ValueError("Unexpected G451 redshift-49 job or phase")

    staged = base / "initial_conditions" / f"g451_reader_inputs_{stage}"
    complete = staged / "COMPLETE"
    if (staged / "FAILED").exists() or complete.read_text().strip() != "G451_PAIRED_READER_INPUTS_VERIFIED":
        raise ValueError(f"Unverified initial conditions in {staged}")
    verify(staged)
    manifest = staged / "artifacts.sha256"
    stage_record = f"{digest(manifest)}  {manifest}"
    receipts = [manifest, complete]
    visited = {own_job, stage}
    low, high = (resolve(base / "analysis", kind, job, stage_record, visited, receipts)
                 for kind, job in ((low_kind, low_job), (high_kind, high_job)))

    branches = (low, high)
    writers = [writer for branch in branches for writer in branch.writers]
    if len(set(writers)) != len(writers) or visited.intersection(writers):
        raise ValueError("The G451 planners refer to repeated writer jobs")
    if any(branch.state == "resource_review" for branch in branches):
        action = ["resource-review"]
    else:
        waiting = [branch.job for branch in branches if branch.state == "waiting"]
        if waiting:
            action = ["follow", low.kind, low.job, high.kind, high.job, *waiting]
        else:
            action = ["compare", *writers]
    return action, branches, receipts


def main(base, *args):
    action, (low, high), receipts = registration(Path(base), *args)
    Path("parents.sha256").write_text("".join(f"{digest(p)}  {p}\n" for p in receipts))
    Path("z49-registration.json").write_text(json.dumps(dict(action=action[0], l12=asdict(low), l13=asdict(high)),
                                                       indent=2) + "\n")
    print(*action)


if __name__ == "__main__":
    main(*sys.argv[1:])
