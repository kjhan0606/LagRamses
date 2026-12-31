"""Publish the measured G451 L13 pair without exposing native snapshot paths."""
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import subprocess
import sys

from g451_l13_history import EPOCHS
from ramses_snapshot_units import M_PER_KPC


TERMINAL = {
    "COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
    "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED",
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


def gas_at_tagged_peak(streaming):
    state = streaming["status"]
    if state != "measured":
        return dict(status=state, reason=streaming["reason"])
    name = streaming["selections"]["tag"]
    native = streaming["profiles"][name]["rings"]
    recorded = streaming["intervals"][name]
    if len(recorded["samples"]) != len(native):
        raise ValueError("G451 tagged-gas profiles differ in length")
    samples = []
    for sample, ring in zip(recorded["samples"], native):
        radius = sample["radius_proper_kpc"]
        if radius != ring["r_kpc"]:
            raise ValueError("G451 tagged-gas sampling changed")
        inward = ring["inward_m_s2"]
        vc = math.sqrt(radius * M_PER_KPC * inward) / 1000. if inward > 0 else None
        samples.append(dict(sample, distinct_amr_cells=ring["distinct_cells"],
                            inward_m_s2=inward, force_equivalent_speed_kms=vc))
    return dict(status=state, samples=samples, resolved_intervals=recorded["intervals"],
                outermost_interval_sample_proper_kpc=recorded["outermost_interval_sample_proper_kpc"])


def measure_status(row):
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
                gas_streaming=gas_at_tagged_peak(row["gas_streaming"]), forecast=forecasts)


def status(base, left, right, analysis, accounting):
    expected = {
        "l": (left, "rar-g451-l13-epoch-l"),
        "q": (right, "rar-g451-l13-epoch-q"),
        "analysis": (analysis, "rar-g451-l13-first-report"),
    }
    jobs = read_jobs(accounting, expected)
    record = dict(group=451, initial_level=13, stage="first_common_snapshot",
                  status="terminal_without_verified_report", verified=False, jobs=jobs)
    if any(row["state"] != "COMPLETED" or row["exit_code"] != "0:0" for row in jobs.values()):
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
    models = {}
    for model, path in snapshots.items():
        row = report["models"][model]
        if row["checkpoint"] != path or str(row["measured_clock"]["job"]) != jobs[model]["job_id"]:
            raise ValueError(f"Report {model} used a different snapshot")
        models[model] = measure_status(row)
    record.update(status="verified", verified=True, aexp=a, redshift=1/a - 1, models=models,
                  common_tagged_streaming_samples_proper_kpc=report["common_tagged_streaming_samples_proper_kpc"])
    return record


if __name__ == "__main__":
    root, l, q, report_id, accounting_file = sys.argv[1:]
    result = status(Path(root), l, q, report_id, Path(accounting_file))
    print(json.dumps(result, indent=2, allow_nan=False))
