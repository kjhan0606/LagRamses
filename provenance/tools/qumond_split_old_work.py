"""Audit the fixed-parent split-work replay without reading any snapshots."""

import json
import math
import re
import sys
from pathlib import Path


def main(root, status, start, steps):
    expected_steps = set(range(start, start + steps))
    logs = sorted(root.glob("rank_*.log"))
    receipts = {}
    errors = []
    for path in logs:
        for line in path.read_text().splitlines():
            if "RAR_QUMOND_SPLIT_OLD_WORK_V1" in line:
                fields = line.split("RAR_QUMOND_SPLIT_OLD_WORK_V1", 1)[1].split()
                step, level, rank, bad_flux, bad_split, invalid = map(int, fields[:6])
                values = tuple(float(value.replace("D", "E")) for value in fields[6:])
                key = step, rank
                if key in receipts or len(values) != 3 or level != 8:
                    raise ValueError(f"Invalid split work receipt {key}")
                receipts[key] = (bad_flux, bad_split, invalid, *values)
            if re.search(r"FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT", line, re.I):
                errors.append(f"{path.name}: {line.strip()}")

    text = (root / "rank_0.log").read_text()
    roster = re.findall(r"RAR_NATIVE_STELLAR_ROSTER_V1\s+(\d+)\s+\S+\s+(\d+)\s+(\d+)", text)
    mass = re.findall(r"RAR_QUMOND_EVOLVE_END_V1\s+(\d+)\s+\S+\s+\S+\s+\S+\s+(\S+)", text)
    masses = [float(value.replace("D", "E")) for _, value in mass]
    reference_mass = 1.00000002426079
    max_mass_error = max((abs(value / reference_mass - 1) for value in masses), default=float("inf"))
    # Every receipt is for an owned local rank. The original native solver still
    # checks the raw internal energy at each published force epoch.
    complete_receipts = set(receipts) == {(step, rank) for step in expected_steps for rank in range(1, 17)}
    valid_receipts = all(row[1] == row[2] == 0 and row[4] > 0 and all(map(math.isfinite, row))
                         for row in receipts.values())
    empty_roster = {int(step) for step, _, _ in roster} == expected_steps and all(
        int(first) == int(second) == 0 for _, first, second in roster
    )
    complete_mass = {int(step) for step, _ in mass} == expected_steps and all(map(math.isfinite, masses))
    passed = (status == 0 and len(logs) == 16 and "Run completed" in text and
              complete_receipts and valid_receipts and empty_roster and complete_mass and
              max_mass_error <= 1e-8 and not errors)
    summary = dict(native_exit=status, first_step=start, requested_steps=steps,
                   receipts=len(receipts), complete_receipts=complete_receipts,
                   negative_flux_events=sum(row[0] for row in receipts.values()),
                   negative_split_events=sum(row[1] for row in receipts.values()),
                   invalid_events=sum(row[2] for row in receipts.values()),
                   minimum_split_thermal=min((row[4] for row in receipts.values()), default=None),
                   total_old_field_work=sum(row[5] for row in receipts.values()),
                   empty_stellar_roster=empty_roster, complete_mass_history=complete_mass,
                   maximum_relative_mass_change=max_mass_error if math.isfinite(max_mass_error) else None,
                   errors=errors[:20], passed=passed,
                   scope="Fixed 256^3 source-enabled QUMOND parent, LLF slope zero. Output policy is recorded separately. No AMR or formed galaxy validation.")
    print(json.dumps(summary, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1]), *map(int, sys.argv[2:])))
