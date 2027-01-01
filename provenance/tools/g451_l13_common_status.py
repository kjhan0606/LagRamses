"""Publish the measured G451 L13 pair without exposing native snapshot paths."""
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from g451_l13_history import EPOCHS
from ramses_snapshot_units import M_PER_KPC, expansion_kinematics


TERMINAL = {
    "COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
    "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED",
}
REPORT_RETRY_RESOURCES = {
    "NODE_FAIL": ("12G", "00:30:00"),
    "BOOT_FAIL": ("12G", "00:30:00"),
    "PREEMPTED": ("12G", "00:30:00"),
    "TIMEOUT": ("12G", "01:00:00"),
    "OUT_OF_MEMORY": ("24G", "00:30:00"),
}


def slurm_time(value):
    try:
        return datetime.fromisoformat(value).astimezone().isoformat()
    except ValueError:
        return None


def read_jobs(accounting, expected):
    with accounting.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="|"))
    by_id = {row["JobIDRaw"]: row for row in rows}
    if len(rows) != len(by_id) or set(by_id) != {job for job, _ in expected.values()}:
        raise ValueError("Slurm accounting did not identify the three G451 L13 jobs")
    result = {}
    for role, (job, name) in expected.items():
        row = by_id[job]
        state = row["State"].split()[0]
        if row["JobName"] != name or state not in TERMINAL:
            raise ValueError(f"Expected the terminal G451 L13 {role} job {job}")
        result[role] = dict(job_id=job, state=state, exit_code=row["ExitCode"],
                            started_at=slurm_time(row["Start"]), ended_at=slurm_time(row["End"]),
                            elapsed_seconds=int(row["ElapsedRaw"]))
    return result


def checkpoint_expansion(snapshot, region, parent_records):
    """Use the sealed output header to evaluate the background expansion."""
    from zoom_paired_ages import read_info

    run = snapshot.parents[1]
    manifest = run / "checkpoint.sha256"
    manifest_bytes = manifest.read_bytes()
    if f"{hashlib.sha256(manifest_bytes).hexdigest()}  {manifest}" not in parent_records:
        raise ValueError(f"The G451 report used a different checkpoint manifest for {run.name}")
    info = snapshot.with_name("info_00001.txt")
    digest = hashlib.sha256(info.read_bytes()).hexdigest()
    if f"{digest}  {info.relative_to(run)}" not in manifest_bytes.decode().splitlines():
        raise ValueError(f"The G451 checkpoint header failed checksum verification for {run.name}")
    background = read_info(info)
    if (background["nstep_coarse"] != region["step"]
            or not math.isclose(background["aexp"], region["aexp"], rel_tol=1e-12)):
        raise ValueError(f"The G451 checkpoint header used a different epoch for {run.name}")
    return expansion_kinematics(*(background[key] for key in (
        "aexp", "H0", "omega_m", "omega_l", "omega_k")))


def gas_at_tagged_peak(streaming, hubble_kms_per_kpc, background_inward_m_s2_per_kpc):
    from g451_rotation_extent import streaming_intervals

    frame = dict(radial_velocity_frame="proper", hubble_kms_per_kpc=hubble_kms_per_kpc,
                 background_inward_m_s2_per_kpc=background_inward_m_s2_per_kpc)
    state = streaming["status"]
    if state != "measured":
        return dict(status=state, reason=streaming["reason"], **frame)
    name = streaming["selections"]["tag"]
    native = streaming["profiles"][name]["rings"]
    measured = streaming_intervals(native, hubble_kms_per_kpc=hubble_kms_per_kpc)
    samples = []
    for sample, ring in zip(measured["samples"], native, strict=True):
        radius = sample["radius_proper_kpc"]
        peculiar_inward = ring["inward_m_s2"]
        vc = math.sqrt(radius * M_PER_KPC * peculiar_inward) / 1000. if peculiar_inward > 0 else None
        background_inward = radius * background_inward_m_s2_per_kpc
        relative_inward = peculiar_inward + background_inward
        hubble_acceleration = (1000. * hubble_kms_per_kpc)**2 * radius / M_PER_KPC
        samples.append(dict(sample, distinct_amr_cells=ring["distinct_cells"],
                            inward_m_s2=peculiar_inward, force_equivalent_speed_kms=vc,
                            background_inward_m_s2=background_inward,
                            relative_gravity_inward_m_s2=relative_inward,
                            relative_gravity_inward_over_H2R=relative_inward / hubble_acceleration,
                            vr_mean_proper_over_hubble=sample["vr_mean_proper_kms"] / sample["hubble_speed_kms"]))
    return dict(status=state, samples=samples, resolved_intervals=measured["intervals"],
                outermost_interval_sample_proper_kpc=measured["outermost_interval_sample_proper_kpc"],
                **frame)


def measure_status(row, hubble_kms_per_kpc, background_inward_m_s2_per_kpc):
    region, aperture = row["region"], row["stellar_aperture"]
    times = row["forecast"]
    if set(times) != {"z49_reference", "z39"}:
        raise ValueError("Expected the two G451 forecast epochs")
    forecasts = {}
    for target, saved in times.items():
        windows = saved["windows"]
        if set(windows) != {"4", "12"}:
            raise ValueError("Expected two recent rate estimates for G451")
        forecasts[target] = {
            count: dict(coarse_step_seconds=estimate["step_s"],
                        steps=estimate["steps"], hours=estimate["hours"])
            for count, estimate in windows.items()
        }
    return dict(active_stars_box=region["active_stars"], stellar_births_box=region["births"],
                sinks_box=row["sinks"], local_stellar_aperture_kpc=aperture["radius_proper_kpc"],
                local_positive_mass_stars=aperture["positive_mass_stars"],
                gas_streaming=gas_at_tagged_peak(row["gas_streaming"], hubble_kms_per_kpc,
                                                background_inward_m_s2_per_kpc), forecast=forecasts)


def sealed_snapshot(base, model, job):
    """Verify the writer's sealed metadata without rehashing the large HDF5 file."""
    run = base / "runs" / f"g451_l13_epoch_{model}_{job}"
    snapshot = run / "output_00001/data_00001.h5"
    if ((run / "FAILED").exists()
            or (run / "COMPLETE").read_text().strip() != f"G451_L13_EPOCH_VERIFIED {model}"
            or snapshot.resolve(strict=True) != snapshot or not snapshot.is_file()):
        raise ValueError("Missing verified native writer output")
    artifacts = (run / "artifacts.sha256").read_text().splitlines()
    for name in ("checkpoint.sha256", "summary.json"):
        digest = hashlib.sha256((run / name).read_bytes()).hexdigest()
        if f"{digest}  {name}" not in artifacts:
            raise ValueError("The writer metadata checksum does not match")
    checkpoint = (run / "checkpoint.sha256").read_text().splitlines()
    entries = dict((name, digest) for digest, name in (line.split(maxsplit=1) for line in checkpoint))
    if (len(checkpoint) != 3 or set(entries) != {"output_00001/" + s for s in
             ("COMPLETE", "data_00001.h5", "info_00001.txt")}
            or any(not re.fullmatch(r"[0-9a-f]{64}", digest) for digest in entries.values())):
        raise ValueError("The native output manifest has unexpected entries")
    if hashlib.sha256((snapshot.parent / "COMPLETE").read_bytes()).hexdigest() != entries["output_00001/COMPLETE"]:
        raise ValueError("The output completion marker is inconsistent")
    summary = json.loads((run / "summary.json").read_text())
    size = snapshot.stat().st_size
    if (summary["model"] != model or not math.isclose(summary["aexp"], EPOCHS["epoch"], rel_tol=1e-11)
            or size <= 0 or size != summary["checkpoint_bytes"]):
        raise ValueError("The checkpoint is inconsistent with the first common stage")
    parents = {f'{hashlib.sha256((run / "checkpoint.sha256").read_bytes()).hexdigest()}  {run / "checkpoint.sha256"}'}
    checkpoint_expansion(snapshot, summary, parents)
    return dict(status="sealed_writer_output", aexp=summary["aexp"], step=summary["step"],
                active_stars=summary["active_stars"], sinks=summary["sinks"], checkpoint_bytes=size,
                recorded_snapshot_sha256=entries["output_00001/data_00001.h5"])


def recovery_status(base, jobs, *, retry_used):
    snapshots = {}
    for model in ("l", "q"):
        job = jobs[model]
        if job["state"] != "COMPLETED" or job["exit_code"] != "0:0":
            snapshots[model] = dict(status="writer_requires_review", state=job["state"])
            continue
        try:
            snapshots[model] = sealed_snapshot(base, model, job["job_id"])
        except (OSError, ValueError, KeyError, TypeError):
            snapshots[model] = dict(status="writer_metadata_unverified")
    pair_sealed = all(row["status"] == "sealed_writer_output" for row in snapshots.values())
    limits = REPORT_RETRY_RESOURCES.get(jobs["analysis"]["state"]) if pair_sealed else None
    recovery = dict(snapshots=snapshots, retry_read_only_report=limits is not None and not retry_used)
    if recovery["retry_read_only_report"]:
        memory, walltime = limits
        recovery["report_retry_resources"] = dict(memory=memory, walltime=walltime)
    if limits is not None and retry_used:
        recovery["report_retry_exhausted"] = True
    return recovery


def status(base, left, right, analysis, accounting, *, retry_used=False):
    expected = {
        "l": (left, "rar-g451-l13-epoch-l"),
        "q": (right, "rar-g451-l13-epoch-q"),
        "analysis": (analysis, "rar-g451-l13-first-report"),
    }
    jobs = read_jobs(accounting, expected)
    record = dict(group=451, initial_level=13, stage="first_common_snapshot",
                  status="terminal_without_verified_report", verified=False, jobs=jobs)
    if any(row["state"] != "COMPLETED" or row["exit_code"] != "0:0" for row in jobs.values()):
        record["recovery"] = recovery_status(base, jobs, retry_used=retry_used)
        return record

    source = base / "analysis" / f"g451_l13_report_first_{analysis}"
    if ((source / "FAILED").exists()
            or (source / "COMPLETE").read_text().strip() != "G451_L13_REPORT_VERIFIED first"):
        raise ValueError("The common output report is missing its verification marker")
    subprocess.run(["sha256sum", "--strict", "--status", "-c", "artifacts.sha256"], cwd=source, check=True)
    snapshots = {
        model: str(base / "runs" / f"g451_l13_epoch_{model}_{job}" / "output_00001" / "data_00001.h5")
        for model, job in (("l", left), ("q", right))
    }
    report = json.loads((source / "report.json").read_text())
    a = report["aexp"]
    if (report["stage"] != "first" or not math.isclose(a, EPOCHS["epoch"], rel_tol=1e-11)
            or (source / "snapshots.txt").read_text().splitlines() != list(snapshots.values())
            or set(report["models"]) != set(snapshots)):
        raise ValueError("Expected the first common G451 L13 snapshot report")
    from g451_rotation_extent import interval_pairs

    parents = set((source / "parents.sha256").read_text().splitlines())
    models = {}
    for model, path in snapshots.items():
        row = report["models"][model]
        if row["checkpoint"] != path or str(row["measured_clock"]["job"]) != jobs[model]["job_id"]:
            raise ValueError(f"Report {model} used a different snapshot")
        expansion = checkpoint_expansion(Path(path), row["region"], parents)
        models[model] = measure_status(row, *expansion)
    gas = [model["gas_streaming"] for model in models.values()]
    common_resolved, common_streaming = None, None
    if all(row["status"] == "measured" for row in gas):
        amr_rejections = {"centre_cell", "radial_resolution"}
        resolved = [{sample["radius_proper_kpc"] for sample in row["samples"]
                     if amr_rejections.isdisjoint(sample["flags"])} for row in gas]
        common_resolved = sorted(set.intersection(*resolved))
        common_streaming = sorted(set.intersection(*(interval_pairs(row["resolved_intervals"]) for row in gas)))
    record.update(status="verified", verified=True, aexp=a, redshift=1/a - 1, models=models,
                  common_resolved_gas_radii_proper_kpc=common_resolved,
                  common_tagged_streaming_samples_proper_kpc=common_streaming)
    return record


if __name__ == "__main__":
    root, l, q, report_id, accounting_file, *attempt = sys.argv[1:]
    if attempt not in ([], ["retry"]):
        raise ValueError("Expected an optional retry flag")
    result = status(Path(root), l, q, report_id, Path(accounting_file), retry_used=bool(attempt))
    print(json.dumps(result, indent=2, allow_nan=False))
