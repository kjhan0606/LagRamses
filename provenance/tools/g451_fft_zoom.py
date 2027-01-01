"""Compare QUMOND force accuracy and wall time in a matched G451 zoom restart."""

import json
from pathlib import Path
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g451_budget import completed_updates
from g451_regrid import compare_samples


ARMS = ("baseline_before", "reused", "baseline_after")
FIRST_STEP = 160
RESIDUAL_LIMIT = 1.e-9
MATCH_LIMIT = 1.e-7


def read_arm(root):
    """Collect completed updates, global inventories and sampled local forces."""
    raw = (root / "rank_0.log").read_bytes()
    text = raw.decode()
    updates = np.array(list(completed_updates(raw.splitlines(keepends=True), "q")))
    np.testing.assert_array_equal(updates[:, 0], [FIRST_STEP + 1, FIRST_STEP + 2])
    assert (np.diff(updates[:, 1:], axis=0) > 0).all()
    fields = records(text, "RAR_QUMOND_PUBLICATION_V1", 10)
    assert fields[0, 2] == 48_444_026 and fields[-1, 0] == FIRST_STEP + 1
    assert (fields[:, 5:7] >= 0).all() and fields[:, 5:7].max() <= RESIDUAL_LIMIT
    assert np.max(np.abs(fields[:, 7])) <= 1.e-12
    gas = records(text, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)
    np.testing.assert_array_equal(gas[:, 0], updates[:, 0] - 1)
    np.testing.assert_allclose(gas[:, 1], updates[:, 1], rtol=1.e-12, atol=0.)
    assert (gas[:, [3, 7, 21]] > 0).all()

    samples, solve_seconds, fft_seconds = [], [], []
    setup_counts = []
    for rank in range(16):
        log = (root / f"rank_{rank}.log").read_text()
        sample = records(log, "RAR_QUMOND_GUESS_SAMPLE_V1", 13)
        assert len(sample) > 0 and (sample[:, 7] > 0).all()
        samples.append(sample)
        solves = records(log, "RAR_QUMOND_GMRES_PROFILE_V1", 6)
        expected = fields[:, 3:5].ravel()
        np.testing.assert_array_equal(solves[:, 1], expected[expected > 0])
        solve_seconds.append(solves[:, 2:].sum(axis=0))
        setups = records(log, "RAR_QUMOND_FFT_SETUP_V1", 2)
        fft_seconds.append(float(setups[:, 1].sum()))
        setup_counts.append(len(setups))
    expected_setups = len(fields) if root.name == "reused" else 0
    assert setup_counts == [expected_setups] * 16, (root, setup_counts)
    wall = float((root / "timing.txt").read_text().splitlines()[-1])
    assert np.isfinite(wall) and wall > 0
    stats = dict(
        launcher_seconds=wall,
        first_update_with_restart_seconds=updates[0, 2],
        second_update_seconds=updates[1, 2] - updates[0, 2],
        last_scale_factor=updates[-1, 1],
        force_publications=int(len(fields)),
        iterations=int(fields[:, 3:5].sum()),
        max_residual=float(fields[:, 5:7].max()),
        logged_fft_setups_per_rank=expected_setups,
        max_logged_fft_setup_seconds_across_ranks=max(fft_seconds),
        max_gmres_seconds_across_ranks=dict(zip(
            ("total", "preconditioner", "operator", "orthogonalization"),
            np.max(solve_seconds, axis=0))),
    )
    return stats, fields, gas, np.concatenate(samples)


def compare(root):
    runs = {arm: read_arm(root / arm) for arm in ARMS}
    _, old_fields, old_gas, old_samples = runs[ARMS[0]]
    accuracy = {}
    for arm in ARMS[1:]:
        _, fields, gas, samples = runs[arm]
        np.testing.assert_array_equal(fields[:, :5], old_fields[:, :5])
        np.testing.assert_array_equal(gas[:, [0, 1, 2, 22]], old_gas[:, [0, 1, 2, 22]])
        np.testing.assert_array_equal(samples[:, :7], old_samples[:, :7])
        np.testing.assert_allclose(fields[:, 9], old_fields[:, 9], rtol=MATCH_LIMIT, atol=0.)
        np.testing.assert_allclose(gas[:, 3:], old_gas[:, 3:], rtol=MATCH_LIMIT, atol=1.e-25)
        accuracy[arm] = compare_samples(old_samples, samples)
        assert accuracy[arm]["max_force_difference_over_rms"] < MATCH_LIMIT
        assert accuracy[arm]["relative_rms_density"] < MATCH_LIMIT
    timing = {arm: runs[arm][0] for arm in ARMS}
    speedup = {
        field: {arm: timing[arm][field] / timing["reused"][field] for arm in ARMS[::2]}
        for field in ("launcher_seconds", "second_update_seconds")
    }
    return dict(arms=timing, accuracy_against_first_baseline=accuracy, speedup_by_control=speedup)


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, allow_nan=False))
