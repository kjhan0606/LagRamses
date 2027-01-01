"""Follow the G451 first-RAR receipts without submitting or modifying any jobs."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from g451_l13_history import EPOCHS, L12_AFTER_Z29, l12_origin_epoch, projection_decision
from g451_z49_registration import JOB


STAGE = "1914681"
EARLY_EPOCHS = ("z49", "z39", "z29")


def job_id(value):
    if not isinstance(value, str) or not JOB.fullmatch(value):
        raise ValueError(f"Invalid G451 job ID {value!r}")
    return value


def read_small(path, evidence, manifest=None):
    """Read only named receipts and analysis products, never a manifest's arbitrary paths."""
    if path.is_symlink() or not path.is_file() or path.stat().st_size > 64 * 1024**2:
        raise ValueError(f"Missing or invalid analysis product {path}")
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if manifest is not None and manifest.get(path.name) != digest:
        raise ValueError(f"Checksum mismatch for {path}")
    if evidence.setdefault(str(path), digest) != digest:
        raise ValueError(f"Product changed during observation {path}")
    return data.decode()


def parse_manifest(contents):
    checksums = {}
    for line in contents.splitlines():
        digest, name = line.split(maxsplit=1)
        name = name.removeprefix("./")
        if not re.fullmatch("[a-f0-9]{64}", digest) or name in checksums:
            raise ValueError(f"Malformed manifest entry for {name}")
        checksums[name] = digest
    if not checksums:
        raise ValueError("Empty analysis manifest")
    return checksums


def receipt(directory, evidence, marker=None):
    if directory.is_symlink() or (directory / "FAILED").exists():
        raise ValueError(f"Invalid or failed analysis {directory}")
    value = read_small(directory / "COMPLETE", evidence).strip()
    if marker is not None and marker != value:
        raise ValueError(f"Unexpected completion marker in {directory}")
    checksums = parse_manifest(read_small(directory / "artifacts.sha256", evidence))

    def product(name):
        return read_small(directory / name, evidence, checksums)

    return value, product


def require_parent(records, path, evidence):
    if f"{evidence[str(path)]}  {path}" not in records.splitlines():
        raise ValueError(f"Missing or different parent {path}")


def verify_pair(base, candidate, stage_manifest, parents, evidence):
    epoch = candidate["epoch"]
    pair_id = job_id(candidate["pair_job"])
    projection_id = job_id(candidate["projected_job"])
    writer = job_id(candidate["lcdm_writer"])
    if len({pair_id, projection_id, writer, STAGE}) != 4:
        raise ValueError("Repeated first-RAR job")
    prefix = f"g451_l13_{epoch}"
    pair = base / "analysis" / f"{prefix}_pair_{pair_id}"
    projected = base / "analysis" / f"{prefix}_projected_{projection_id}"
    _, native = receipt(pair, evidence, f"G451_L13_{epoch.upper()}_PAIR_VERIFIED")
    _, sky = receipt(projected, evidence, f"G451_L13_{epoch.upper()}_PROJECTED_VERIFIED")
    for directory in (pair, projected):
        require_parent(parents, directory / "artifacts.sha256", evidence)
    source = native("parents.sha256")
    require_parent(source, stage_manifest, evidence)
    projected_source = sky("parents.sha256")
    require_parent(projected_source, pair / "artifacts.sha256", evidence)
    if native("projected-job.txt").strip() != projection_id:
        raise ValueError("Mismatched projected job")
    copied = parse_manifest(sky("inputs.sha256"))
    direct = {}
    for name in ("snapshots.txt", "stellar_rar.json", "rotation_review.json"):
        direct[name] = native(name)
        if direct[name] != read_small(projected / name, evidence, copied):
            raise ValueError(f"Projection changed the native {name}")
        require_parent(projected_source, pair / name, evidence)
    review = json.loads(direct["rotation_review.json"])
    if review["stage"] != f"l13-{epoch}" or review["decision"] != "compare_stellar_frame_curves":
        raise ValueError("Inconsistent stellar selection")
    if projection_decision(json.loads(sky("equal_acceleration.json")), epoch) != "outward_low_acceleration":
        raise ValueError("Missing declining low-acceleration projection")
    projected_rotation = json.loads(sky("projected_rotation.json"))
    if projected_rotation["stage"] != f"l13-{epoch}" or projected_rotation["status"] != "evaluated":
        raise ValueError("Different projected rotation stage or status")
    beams = json.loads(sky("beam_rotation.json"))
    if beams["stage"] != projected_rotation["stage"] or beams["status"] != "evaluated":
        raise ValueError("Different beam projection stage or status")
    profile = json.loads(direct["stellar_rar.json"])
    paths = direct["snapshots.txt"].split()
    if (paths != [f"l13-{epoch}", *(profile["models"][m]["snapshot"] for m in "lq")]
            or profile["stage"] != paths[0] or not math.isclose(profile["aexp"], EPOCHS[epoch], rel_tol=1e-11)):
        raise ValueError("Different native stellar profile and pair inputs")
    return paths, source, projected_source


def verify_comparison(base, job, epoch, product, registration, candidate, native, stage_manifest, evidence):
    require_parent(product("initial_inputs.sha256"), stage_manifest, evidence)
    result = json.loads(product("comparison.json"))
    if result["mode"] != f"compare-{epoch}" or not math.isclose(result["aexp"], EPOCHS[epoch], rel_tol=1e-11):
        raise ValueError("Wrong comparison epoch")
    writers = {}
    snapshots = {}
    runs = []
    for i, level in enumerate(("l12", "l13")):
        branch = registration[level]
        profile = result["stellar_rar_resolution"]["profiles"][level]
        if (branch["state"] != "ready" or branch["kind"] != f"{level}-{epoch}"
                or profile["stage"] != branch["kind"] or not math.isclose(profile["aexp"], EPOCHS[epoch], rel_tol=1e-11)):
            raise ValueError("Unverified G451 writer pair")
        writers[level] = dict(zip("lq", map(job_id, branch["writers"]), strict=True))
        snapshots[level] = {}
        for model, writer in writers[level].items():
            run = base / "runs" / f"g451_{level}_{epoch}_{model}_{writer}"
            runs.append(str(run))
            row = result["models"][model]
            path = Path(row["snapshots"][i])
            if (len(row["snapshots"]) != 2 or len(row["manifest_digests"]) != 2 or path.parents[1] != run
                    or not re.fullmatch(r"output_(\d{5})/data_\1\.h5", str(path.relative_to(run)))
                    or profile["models"][model]["snapshot"] != str(path)):
                raise ValueError("Comparison snapshot does not match the registered writers")
            snapshots[level][model] = str(path)
            if level == "l13":
                for name in ("artifacts.sha256", "checkpoint.sha256"):
                    key = f"{row['manifest_digests'][i][name]}  {run / name}"
                    if key not in native[1].splitlines() or (name == "checkpoint.sha256" and key not in native[2].splitlines()):
                        raise ValueError(f"Native L13 {name} differs from the comparison")
    if (len(set(writers["l12"].values()) | set(writers["l13"].values())) != 4 or product("runs.txt").splitlines() != [runs[i] for i in (0, 2, 1, 3)]
            or writers["l13"]["l"] != candidate["lcdm_writer"]
            or native[0] != [f"l13-{epoch}", *snapshots["l13"].values()]):
        raise ValueError("Different comparison and native G451 inputs")
    return dict(status="ready", stage=STAGE, epoch=epoch, pair_job=candidate["pair_job"],
                projected_job=candidate["projected_job"], comparison_job=job,
                snapshots=snapshots, writers=writers, evidence=evidence)


def observe(base, root, fixed, *, include_plans=False):
    job = job_id(root)
    stage = base / "initial_conditions" / f"g451_reader_inputs_{STAGE}"
    stage_manifest = stage / "artifacts.sha256"
    evidence = {}
    if (stage / "FAILED").exists() or read_small(stage / "COMPLETE", evidence).strip() != "G451_PAIRED_READER_INPUTS_VERIFIED":
        raise ValueError("Unverified G451 initial stage")
    parse_manifest(read_small(stage_manifest, evidence))
    mode = "register-first-rar"
    visited = {STAGE}
    resumed_plans = None
    while True:
        if job in visited:
            raise ValueError(f"Repeated G451 registrar or comparison {job}")
        visited.add(job)
        directory = base / "analysis" / f"g451_ic_resolution_{mode}_{job}"
        if not (directory / "COMPLETE").exists() and not (directory / "FAILED").exists():
            return dict(status="waiting", job=job, mode=mode)
        marker, product = receipt(directory, evidence)
        if mode.startswith("compare-"):
            if marker != f"G451_IC_RESOLUTION_VERIFIED {mode}":
                raise ValueError("Invalid comparison marker")
            result = verify_comparison(base, job, epoch, product, registration, candidate, native,
                                       stage_manifest, evidence)
            if include_plans:
                result["plans"] = {level: job_id(registration[level]["job"]) for level in ("l12", "l13")}
            return result

        parents = product("parents.sha256")
        require_parent(parents, stage_manifest, evidence)
        action = product("prerequisites.txt").split()
        if mode == "register-first-rar":
            report = json.loads(product("first-rar.json"))
            if report["action"] != action:
                raise ValueError("Different first-RAR action and prerequisites")
            if marker == "G451_FIRST_RAR_FOLLOWS_ANALYSIS":
                if len(action) != 2 or action[0] != "follow":
                    raise ValueError("Invalid first-RAR follow action")
                if job_id(action[1]) == job:
                    raise ValueError("Loop in first-RAR prerequisite")
                job = job_id(product("analysis_job.txt").strip())
                if action[1] == job:
                    raise ValueError("The first-RAR registrar cannot follow itself")
                continue
            if marker == "G451_FIRST_RAR_REVIEW_VERIFIED":
                if len(action) == 2 and action[0] == "resource-review":
                    return dict(status="review", reason=action[0], job=job_id(action[1]))
                if action == ["no-comparable-epoch"]:
                    return dict(status="review", reason=action[0], job=job)
                if len(action) != 3 or action[0] != "already-registered" or action[1] not in EARLY_EPOCHS:
                    raise ValueError("Invalid pre-registered RAR action")
                job = job_id(fixed[action[1]])
            elif marker == "G451_FIRST_RAR_COMPARISON_REGISTERED":
                if len(action) == 5 and action[0] == "register" and action[1] in L12_AFTER_Z29:
                    job_id(action[2])
                    job_id(action[3])
                elif (len(action) == 6 and action[0] == "register-from-l12"
                        and action[1] in ("z29", *L12_AFTER_Z29) and action[2].startswith("l12-")):
                    l12_origin_epoch(action[1], action[2].removeprefix("l12-"))
                    resumed_plans = (action[2], job_id(action[3]), job_id(action[4]))
                else:
                    raise ValueError("Invalid late RAR action")
                job = job_id(product("analysis_job.txt").strip())
            else:
                raise ValueError("Unexpected G451 first-RAR marker")
            candidate = report["stellar_clock"]
            epoch = action[1]
            if candidate["epoch"] != epoch or candidate["projected_job"] != action[-1]:
                raise ValueError("Wrong stellar clock candidate")
            native = verify_pair(base, candidate, stage_manifest, parents, evidence)
            mode = f"register-{epoch}"
            continue

        registration = json.loads(product("z49-registration.json"))
        prefix = f"G451_IC_RESOLUTION_{epoch.upper()}"
        expected = {prefix + "_FOLLOWS_RESTART": "follow", prefix + "_L12_SUBMITTED": "advance-resolution",
                    prefix + "_SUBMITTED": "compare", prefix + "_EARLIER_SCIENCE_EPOCH": "earlier-science-epoch",
                    f"G451_IC_RESOLUTION_AWAITS_{epoch.upper()}_OUTPUTS": "resource-review"}
        if marker not in expected or expected[marker] != action[0] or action[0] != registration["action"]:
            raise ValueError("Invalid resolution registration")
        if action[0] in ("resource-review", "earlier-science-epoch"):
            if len(action) != 1:
                raise ValueError("Invalid resolution review action")
            return dict(status="review", reason=action[0], job=job)
        low, high = registration["l12"], registration["l13"]
        plans = [job_id(row["job"]) for row in (low, high)]
        if resumed_plans is not None:
            if resumed_plans != (low["kind"], *plans) or high["kind"] != f"l13-{epoch}":
                raise ValueError("The resumed registrar changed its L12 or L13 source")
            resumed_plans = None
        if plans[0] == plans[1] or visited.intersection(plans):
            raise ValueError("Repeated G451 resolution plan")
        if action[0] == "follow":
            waiting = [row["job"] for row in (low, high) if row["state"] == "waiting"]
            if not waiting or action[1:] != [low["kind"], plans[0], high["kind"], plans[1], *waiting]:
                raise ValueError("Different resolution continuation and planner links")
        if action[0] == "advance-resolution":
            if (epoch in ("z49", "z39") or low["state"] != "ready" or high["state"] != "ready"
                    or len(low["writers"]) != 2
                    or action[1:] != [plans[0], *map(job_id, low["writers"]), plans[1]]):
                raise ValueError("Invalid L12 advance")
            job_id(product("l12-planner.txt").strip())
        if action[0] == "compare":
            if (len(action) != 5 or len(set(action[1:])) != 4
                    or action[1:] != low["writers"] + high["writers"]
                    or visited.union(plans).intersection(map(job_id, action[1:]))):
                raise ValueError("Comparison and registration use different writers")
            mode = f"compare-{epoch}"
        job = job_id(product("analysis_job.txt").strip())
        if job in plans or job in action[1:]:
            raise ValueError("Repeated resolution child")


def resolve_first(base: Path, root, fixed, *, include_plans=False):
    """Return the next unresolved job, a verified result or a reason for review."""
    try:
        if set(fixed) != set(EARLY_EPOCHS) or len({STAGE, job_id(root), *map(job_id, fixed.values())}) != 5:
            raise ValueError("Invalid G451 first-RAR registrations")
        return observe(base, root, fixed, include_plans=include_plans)
    except (OSError, ValueError, TypeError, KeyError, IndexError) as exc:
        return dict(status="review", reason=str(exc))


if __name__ == "__main__":
    base, root, *early = sys.argv[1:]
    print(json.dumps(resolve_first(Path(base), root, dict(zip(EARLY_EPOCHS, early, strict=True))),
                     allow_nan=False))
