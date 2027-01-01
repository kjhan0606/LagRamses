"""Resolve one verified z71 registration, including a split high-resolution restart."""
import json
from pathlib import Path
import sys

from g451_first_rar_observer import job_id, receipt


REVISION = "a8b2c8b5e23a6ebf009917a714e1a4469605e9c0"
STAGE = "1914681"
LOW = "1919454"


def resolve(root, registrar, high):
    evidence = {}
    folder = root/("g451_ic_resolution_register-z71_"+job_id(registrar))
    marker, read = receipt(folder, evidence)
    if read("revision.txt").strip() != REVISION:
        raise ValueError("Unexpected resolution registration revision")
    if marker == "G451_IC_RESOLUTION_AWAITS_Z71_OUTPUTS":
        return dict(action="review", evidence=evidence)
    child = job_id(read("analysis_job.txt").strip())
    fields = read("prerequisites.txt").splitlines()
    if len({child, registrar, job_id(high), STAGE, LOW}) != 5 or not fields or fields[0] != STAGE:
        raise ValueError("Repeated child or invalid reader stage")
    if marker == "G451_IC_RESOLUTION_Z71_FOLLOWS_RESTART":
        if len(fields) != 5 or fields[1:3] != [LOW, high]:
            raise ValueError("Unexpected partial restart")
        plan = job_id(fields[3])
        if plan in (STAGE, LOW, high, registrar, child):
            raise ValueError("Repeated planner")
        action, sources = "follow", [plan]
    elif marker == "G451_IC_RESOLUTION_Z71_SUBMITTED":
        if len(fields) != 6:
            raise ValueError("Expected four final z71 writers")
        sources = list(map(job_id, fields[1:5]))
        if len(set(sources+[registrar, child, STAGE, LOW, high])) != 9:
            raise ValueError("Invalid comparison writer list")
        action, plan = "measure", high
    else:
        raise ValueError("Unexpected z71 registration")
    dependencies = fields[-1].split(":")
    if (dependencies[0] != registrar or len(set(dependencies)) != len(dependencies)
            or not set(dependencies[1:]).issubset(sources)):
        raise ValueError("Unrelated registration dependencies")
    return dict(action=action, job=child, high=plan, evidence=evidence)


def dependency(line, child, action, current):
    """A previous success needs no new dependency on an expired Slurm record."""
    suffix = "compare" if action == "measure" else "register"
    fields = line.strip().split("|")
    if (len(fields) != 4 or fields[:2] != [child, "rar-g451-ic-resolution-z71-"+suffix]
            or child == current):
        raise ValueError("Missing or unrelated registration child")
    if fields[2:] == ["COMPLETED", "0:0"]:
        return current
    if fields[2] in ("PENDING", "RUNNING", "CONFIGURING", "COMPLETING"):
        return current+":"+child
    raise ValueError("Registration child not live or successful")


if __name__ == "__main__":
    if sys.argv[1] == "resolve":
        result = resolve(Path(sys.argv[2]), *sys.argv[3:])
        Path("observed.json").write_text(json.dumps(result, indent=2)+"\n")
        print(result["action"], result.get("job", "-"), result.get("high", "-"))
    elif sys.argv[1] == "dependency":
        print(dependency(sys.stdin.read(), *sys.argv[2:]))
    else:
        raise ValueError("Unknown action")
