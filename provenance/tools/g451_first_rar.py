"""Select the resolution control for the first declining low-acceleration G451 pair."""

import json
from pathlib import Path
import re
import sys

from g451_l13_history import LATE_EPOCHS, l12_origin_epoch, projection_decision
from g451_z49_registration import JOB, PLANNERS, digest, initial_receipts, resolve, verify


SCIENCE_EPOCHS = ("z49", *(f"z{z}" for z in LATE_EPOCHS))


def checked_products(directory, marker, receipts, *, parent_record=None):
    complete = directory / "COMPLETE"
    if (directory / "FAILED").exists():
        raise ValueError(f"G451 analysis failed in {directory}")
    if not complete.is_file():
        return None
    if complete.read_text().strip() != marker:
        raise ValueError(f"Unexpected G451 result in {directory}")
    verify(directory)
    manifest = directory / "artifacts.sha256"
    products = {line.split(maxsplit=1)[1] for line in manifest.read_text().splitlines()}
    if parent_record is not None and (
            "parents.sha256" not in products
            or parent_record not in (directory / "parents.sha256").read_text().splitlines()):
        raise ValueError(f"Different G451 source record in {directory}")
    receipts.extend((manifest, complete))
    return products


def recorded_job(directory, filename, products, visited):
    if filename not in products:
        raise ValueError(f"Missing verified job pointer {filename} in {directory}")
    job = (directory / filename).read_text().strip()
    if not JOB.fullmatch(job) or job in visited:
        raise ValueError(f"Invalid or repeated G451 job in {directory}. {job}")
    return job


def registered_lower(analysis, start, stage_record, visited, receipts, *, epoch="z29"):
    """Use a previously scheduled control as the L12 restart source."""
    job = start
    prefix = f"G451_IC_RESOLUTION_{epoch.upper()}"
    markers = {
        f"{prefix}_FOLLOWS_RESTART",
        f"{prefix}_L12_SUBMITTED",
        f"{prefix}_SUBMITTED",
        f"G451_IC_RESOLUTION_AWAITS_{epoch.upper()}_OUTPUTS",
    }
    while True:
        if not JOB.fullmatch(job) or job in visited:
            raise ValueError(f"Invalid or repeated {epoch} registrar")
        visited.add(job)
        directory = analysis / f"g451_ic_resolution_register-{epoch}_{job}"
        complete = directory / "COMPLETE"
        marker = complete.read_text().strip() if complete.is_file() else ""
        products = checked_products(directory, marker, receipts, parent_record=stage_record)
        if products is None:
            return ["follow", job]
        if marker not in markers:
            raise ValueError(f"Unexpected {epoch} prerequisite in {directory}")
        if marker == f"G451_IC_RESOLUTION_AWAITS_{epoch.upper()}_OUTPUTS":
            return ["resource-review", job]
        next_job = recorded_job(directory, "analysis_job.txt", products, visited)
        if marker != f"{prefix}_SUBMITTED":
            job = next_job
            continue
        if "z49-registration.json" not in products:
            raise ValueError(f"Missing verified L12 restart source in {directory}")
        record = json.loads((directory / "z49-registration.json").read_text())["l12"]
        if record["kind"] != f"l12-{epoch}" or record["state"] != "ready":
            raise ValueError(f"The terminal {epoch} comparison has no verified L12 plan")
        origin = resolve(analysis, record["kind"], record["job"], stage_record, visited, receipts, epoch)
        if origin.state != "ready" or list(origin.writers) != record["writers"]:
            raise ValueError(f"The L12 {epoch} writers differ from the recorded comparison")
        return ["ready", origin.job]


def first_rar(base, own_job, stage, high_root, low_registration, start=None, low_kind=None):
    if (not all(JOB.fullmatch(job) for job in (own_job, stage, high_root, low_registration))
            or len({own_job, stage, high_root, low_registration}) != 4):
        raise ValueError("Invalid first-RAR registration inputs")
    if (start is None) != (low_kind is None):
        raise ValueError("A resumed G451 search needs both a starting epoch and an L12 source")
    low_origin = None
    if start is not None:
        if start not in SCIENCE_EPOCHS[1:] or not low_kind.startswith("l12-"):
            raise ValueError("Invalid resumed G451 search")
        low_origin = "z39" if low_kind in ("l12-z39-registration", "l12-z39-comparison") else low_kind.removeprefix("l12-")
        if start != "z39":
            l12_origin_epoch(start, low_origin)
        elif low_origin != "z39":
            raise ValueError("The redshift-39 search must reuse the existing L12 control")
    stage_record, receipts = initial_receipts(base, stage)
    analysis = base / "analysis"
    visited = {own_job, stage}
    kind = "l13-z71" if start is None else f"l13-{start}"
    job = high_root
    epochs = SCIENCE_EPOCHS if start is None else SCIENCE_EPOCHS[SCIENCE_EPOCHS.index(start):]
    for epoch, successor in zip(epochs, (*epochs[1:], None), strict=True):
        high = resolve(analysis, kind, job, stage_record, visited, receipts, epoch)
        if high.state == "waiting":
            return ["follow", high.job], receipts, None
        if high.state == "resource_review":
            return ["resource-review", high.job], receipts, None
        if high.state != "ready":
            raise ValueError(f"Unexpected high-resolution decision for {epoch}. {high.state}")
        plan = analysis / f"{PLANNERS[high.kind]}_{high.job}"
        plan_products = {row.split(maxsplit=1)[1] for row in (plan / "artifacts.sha256").read_text().splitlines()}
        pair_job = recorded_job(plan, f"{epoch}-analysis.txt", plan_products, visited)
        visited.add(pair_job)
        pair = analysis / f"g451_l13_{epoch}_pair_{pair_job}"
        plan_record = f"{digest(plan / 'artifacts.sha256')}  {plan / 'artifacts.sha256'}"
        pair_products = checked_products(pair, f"G451_L13_{epoch.upper()}_PAIR_VERIFIED",
                                         receipts, parent_record=plan_record)
        if pair_products is None:
            return ["follow", pair_job], receipts, None
        if stage_record not in (pair / "parents.sha256").read_text().splitlines():
            raise ValueError("The stellar pair used a different G451 input stage")
        if "rotation_review.json" not in pair_products:
            raise ValueError("Missing high-resolution rotation review")
        review = json.loads((pair / "rotation_review.json").read_text())
        if review["stage"] != f"l13-{epoch}":
            raise ValueError("The stellar review used a different epoch")
        if review["decision"] == "compare_stellar_frame_curves":
            projected_job = recorded_job(pair, "projected-job.txt", pair_products, visited)
            visited.add(projected_job)
            projected = analysis / f"g451_l13_{epoch}_projected_{projected_job}"
            pair_record = f"{digest(pair / 'artifacts.sha256')}  {pair / 'artifacts.sha256'}"
            products = checked_products(projected, f"G451_L13_{epoch.upper()}_PROJECTED_VERIFIED",
                                        receipts, parent_record=pair_record)
            if products is None:
                return ["follow", projected_job], receipts, None
            if "equal_acceleration.json" not in products:
                raise ValueError("Missing verified projected acceleration comparison")
            result = json.loads((projected / "equal_acceleration.json").read_text())
            if projection_decision(result, epoch) == "outward_low_acceleration":
                stellar_clock = dict(epoch=epoch, pair_job=pair_job, projected_job=projected_job,
                                     lcdm_writer=high.writers[0])
                if epoch == "z39" or (start is None and epoch in ("z49", "z29")):
                    return ["already-registered", epoch, projected_job], receipts, stellar_clock
                if start is not None:
                    if low_kind == "l12-z39-comparison":
                        lower = registered_lower(analysis, low_registration, stage_record, visited, receipts, epoch=low_origin)
                    else:
                        low = resolve(analysis, low_kind, low_registration, stage_record, visited, receipts, low_origin)
                        if low.state not in ("ready", "waiting", "resource_review"):
                            raise ValueError("The resumed comparison lacks its matched L12 restart source")
                        lower = [{"ready": "ready", "waiting": "follow", "resource_review": "resource-review"}[low.state], low.job]
                    if lower[0] != "ready":
                        return lower, receipts, stellar_clock
                    return ["register-from-l12", epoch, f"l12-{low_origin}", lower[1], high.job, projected_job], receipts, stellar_clock
                lower = registered_lower(analysis, low_registration, stage_record, visited, receipts)
                if lower[0] != "ready":
                    return lower, receipts, stellar_clock
                return ["register", epoch, lower[1], high.job, projected_job], receipts, stellar_clock
        elif review["decision"] not in ("continue_hydro", "present_epoch_without_comparable_rotation"):
            raise ValueError("Unexpected decision in the high-resolution stellar review")
        if successor is None:
            break
        source, products = (plan, plan_products) if epoch == "z49" else (pair, pair_products)
        job = recorded_job(source, f"{successor}-planner.txt", products, visited)
        kind = f"l13-{successor}"
        destination = analysis / f"{PLANNERS[kind]}_{job}"
        if (destination / "FAILED").exists():
            raise ValueError(f"G451 planner failed in {destination}")
        if not (destination / "COMPLETE").is_file():
            return ["follow", job], receipts, None
    return ["no-comparable-epoch"], receipts, None


if __name__ == "__main__":
    base, *args = sys.argv[1:]
    action, records, stellar_clock = first_rar(Path(base), *args)
    Path("parents.sha256").write_text("".join(
        f"{digest(path)}  {path}\n" for path in dict.fromkeys(records)))
    Path("first-rar.json").write_text(json.dumps(dict(action=action, stellar_clock=stellar_clock), indent=2) + "\n")
    print(*action)
