"""Summarize a completed or interrupted QUMOND pressure-rescue diagnostic."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path

TAG = "RAR_QUMOND_PRESSURE_RESCUE_V1"
ERROR = re.compile(
    r"FATAL:|ERROR:|MPI_ABORT|QUMOND composite publication failed|nonpositive raw|"
    r"pressure rescue.*(?:failed|rejected|encountered|nonpositive|cannot)|Abort\(",
    re.I,
)


def inspect(root: Path, state: str) -> tuple[dict, list[dict]]:
    root = root.resolve(strict=True)
    records = []
    errors = []
    for log in sorted(root.glob("rank_*.log")):
        with log.open(errors="replace") as stream:
            for line_no, line in enumerate(stream, 1):
                if TAG in line:
                    if log.name != "rank_0.log":
                        raise ValueError("Energy ledger unexpectedly reported by another rank")
                    fields = line.split(TAG, 1)[1].split()
                    if len(fields) != 8:
                        raise ValueError(f"Malformed ledger at {log.name}:{line_no}")
                    try:
                        step, level, count, invalid = (int(x) for x in fields[:4])
                        aexp, delta, thermal, minimum = (float(x.replace("D", "E")) for x in fields[4:])
                    except ValueError as exc:
                        raise ValueError(f"Unparseable ledger at {log.name}:{line_no}") from exc
                    ratio = delta / thermal if math.isfinite(delta) and math.isfinite(thermal) and thermal > 0 else None
                    if ratio is not None and not math.isfinite(ratio):
                        ratio = None
                    records.append(dict(step=step, level=level, corrected_cells=count,
                                        invalid_cells=invalid, aexp=aexp, delta_code=delta,
                                        thermal_code=thermal, minimum_code=minimum,
                                        per_step_fraction=ratio))
                if ERROR.search(line) and len(errors) < 50:
                    errors.append(dict(file=log.name, line=line_no, message=line.strip()[:500]))
    if any(b["step"] <= a["step"] for a, b in zip(records, records[1:])):
        raise ValueError("Non-increasing or duplicated energy ledger steps")
    valid = all(all(math.isfinite(r[x]) for x in ("aexp", "delta_code", "thermal_code", "minimum_code"))
                and r["corrected_cells"] >= 0 and r["invalid_cells"] == 0
                and r["delta_code"] >= 0 and r["thermal_code"] > 0 and r["minimum_code"] > 0
                and r["per_step_fraction"] is not None
                for r in records)
    max_ratio = max((r["per_step_fraction"] for r in records if r["per_step_fraction"] is not None), default=None)
    max_cells = max((r["corrected_cells"] for r in records), default=None)
    events = sum(r["corrected_cells"] for r in records)
    outputs = sorted(p.name for p in root.glob("output_[0-9]*") if p.is_dir())
    backups = sorted(p.name for p in root.glob("backup_*") if p.is_dir())
    completed = (root / "COMPLETE").is_file()
    failed = (root / "FAILED").is_file()
    outcome = dict(
        slurm_state=state.strip(),
        producer_completion_marker=completed,
        producer_failure_marker=failed,
        records=len(records),
        first_step=records[0]["step"] if records else None,
        last_step=records[-1]["step"] if records else None,
        last_scale_factor=records[-1]["aexp"] if records and math.isfinite(records[-1]["aexp"]) else None,
        corrected_cell_events=events,
        max_corrected_cells=max_cells,
        max_corrected_cell_fraction=max_cells / 256**3 if max_cells is not None else None,
        max_per_step_code_energy_fraction=max_ratio,
        min_recorded_internal_energy=min((r["minimum_code"] for r in records if math.isfinite(r["minimum_code"])), default=None),
        ledger_valid=valid if records else None,
        source_epoch_passed=math.isfinite(records[-1]["aexp"]) and records[-1]["aexp"] > 0.04752 if records else False,
        output_directories=outputs,
        output_00001_is_parent_link=(root / "output_00001" / "data_00001.h5").is_symlink(),
        backup_directories=backups,
        error_excerpt=errors,
        interpretation=("Per-step energy ratios use code units at a common epoch within each step. "
                        "Event count sums cell-step corrections, not unique cells. A completed analysis "
                        "does not establish that the simulation succeeded or that a galaxy formed."),
    )
    return outcome, records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("state")
    args = parser.parse_args()
    summary, rows = inspect(args.root, args.state)
    Path("summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    if rows:
        with Path("energy_history.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    else:
        Path("energy_history.csv").write_text("step,level,corrected_cells,invalid_cells,aexp,delta_code,thermal_code,minimum_code,per_step_fraction\n")
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
