"""Verify an eight-step G451 FFT replay and the native feedback ledgers."""
from pathlib import Path
import json
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g451_cooling_reuse_compare import compare_native_snapshots


LIMIT = 2.e-12
ACCRETION = "RAR_NATIVE_SINK_ACCRETION_V1"
BIRTH = "RAR_STELLAR_BIRTH_V1"
EXACT = ("RAR_STELLAR_COMMIT_V1", "RAR_AGN_COMMIT_V1", "RAR_QUMOND_SOURCE_GENERATION_V1")


def accretion_rows(lines):
    parts = [line.split()[1:] for line in lines if line.strip().startswith(ACCRETION + " ")]
    keys = np.array([row[:5] for row in parts], dtype=np.int64).reshape(-1, 5)
    if not parts:
        return keys, np.empty((0, 0))
    values = np.array([row[5:] for row in parts], dtype=float)
    if not np.all(values.shape[1] == 9 + 2 * keys[:, 4]) or not np.isfinite(values).all():
        raise ValueError("Invalid native sink accretion ledger")
    return keys, values


def max_relative(reference, candidate):
    floor = np.finfo(float).tiny
    scale = np.maximum(np.maximum(np.max(abs(reference), axis=0), np.max(abs(candidate), axis=0)), floor)
    relative = np.max(np.max(abs(candidate - reference), axis=0) / scale)
    if not np.isfinite(relative) or relative > LIMIT:
        raise ValueError(f"Native accretion receipt changed by {relative:g}")
    return float(relative)


def compare(root):
    arms = ("baseline", "reused")
    logs = [(root / arm / "rank_0.log").read_text() for arm in arms]
    snapshots = tuple(root / arm / "output_00001/data_00001.h5" for arm in arms)
    result = compare_native_snapshots(snapshots, relative_roundoff=LIMIT)
    if result["step"] != 8 or min(result["stars"], result["sinks"]) <= 0:
        raise ValueError("Expected evolved stellar and black-hole populations in both runs")

    publication = [records(log, "RAR_QUMOND_PUBLICATION_V1", 10) for log in logs]
    np.testing.assert_array_equal(publication[0][:, :5], publication[1][:, :5])
    if not len(publication[0]) or any(not np.isfinite(a).all() or np.max(a[:, 5:7]) > 1.e-9 for a in publication):
        raise ValueError("Missing or nonconvergent gravity publications")
    timings = [[float(value) for value in re.findall(
        r"Time elapsed since last coarse step:\s+([0-9.]+)", log)] for log in logs]
    if any(len(values) != 8 for values in timings):
        raise ValueError("Expected eight timed coarse steps")
    setups = re.findall(r"^RAR_QUMOND_FFT_SETUP_V1\s+\d+\s+(\S+)$", logs[1], re.MULTILINE)
    if len(setups) != len(publication[1]):
        raise ValueError(f"Expected one FFT setup for each native publication, found {len(setups)}")

    counts = dict.fromkeys((*EXACT, BIRTH, ACCRETION), 0)
    worst_birth_error = 0.
    worst_event_error = 0.
    group_totals = {}
    for rank in range(4):
        traces = [(root / arm / f"rank_{rank}.log").read_text().splitlines() for arm in arms]
        for marker in EXACT:
            old, new = ([line for line in trace if line.strip().startswith(marker)] for trace in traces)
            if old != new:
                raise ValueError(f"Rank {rank} changed the {marker} ledger")
            counts[marker] += len(old)
        births = [[line.split()[1:] for line in trace if line.strip().startswith(BIRTH + " ")]
                  for trace in traces]
        old, new = births
        # Step, level, cell, identity, time, volume, and total birth mass must match.
        if [row[:7] for row in old] != [row[:7] for row in new]:
            raise ValueError(f"Rank {rank} changed stellar births")
        counts[BIRTH] += len(old)
        if old:
            values = [np.array([row[7:] for row in arm], dtype=float) for arm in births]
            worst_birth_error = max(worst_birth_error, max_relative(*values))
        (ids, expected), (other_ids, measured) = map(accretion_rows, traces)
        np.testing.assert_array_equal(ids, other_ids)
        if not len(ids):
            continue
        np.testing.assert_array_equal(expected[:, [0, 1, 4]], measured[:, [0, 1, 4]])
        counts[ACCRETION] += len(ids)
        worst_event_error = max(worst_event_error, max_relative(expected, measured))
        for group in np.unique(ids[:, [0, 3]], axis=0):
            pick = np.all(ids[:, [0, 3]] == group, axis=1)
            totals = group_totals.setdefault(tuple(group), np.zeros((2, 3)))
            totals += [values[pick][:, [2, 3, 5]].sum(axis=0) for values in (expected, measured)]
    if not all(counts.values()):
        raise ValueError(f"The replay did not exercise all ledgers: {counts}")
    worst_integral_error = max(max_relative(old[None, :], new[None, :]) for old, new in group_totals.values())
    result.update(
        publications=len(publication[1]), shared_fft_setups=len(setups),
        shared_fft_setup_seconds=sum(map(float, setups)),
        maximum_relative_solver_residual=max(float(np.max(a[:, 5:7])) for a in publication),
        coarse_step_seconds=dict(zip(arms, timings, strict=True)), verified_ledger_records=counts,
        max_birth_donor_relative_difference=worst_birth_error,
        max_accretion_event_relative_difference=worst_event_error,
        max_accretion_budget_relative_difference=worst_integral_error)
    return result


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, allow_nan=False))
