"""Compare frozen AMR fields and FFT setup counts on the same layout."""
import json
from pathlib import Path
import re
import sys

import numpy as np


def read_metrics(path):
    with path.open("rb") as stream:
        count = int(np.fromfile(stream, "<i4", 1)[0])
        leaves = np.fromfile(stream, "<i4", count)
        values = np.fromfile(stream, "<f8").reshape(count, 13)
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite AMR data in {path}")
    return leaves, values


def compare(root):
    result = {}
    # The shared source path and the reference are both binary64. This
    # checks roundoff well below the independently checked solver tolerance.
    roundoff = 256 * np.finfo(float).eps
    residual_tolerance = 1.e-9
    for layout, ranks in (("serial", 1), ("distributed", 4), ("sparse", 4)):
        rows = []
        for repeat in (1, 2):
            timings = {}
            histories = []
            for method, wanted in (("separate", 2), ("shared", 1)):
                directory = root / f"{layout}-{repeat}-{method}"
                durations, setups = [], []
                for rank in range(ranks):
                    metrics = json.loads((directory / f"gas64.{ranks}.{rank}.metrics").read_text())
                    if not all(0. <= metrics[key] <= residual_tolerance for key in ("residual_newton", "residual_qumond")):
                        raise ValueError(f"Nonconvergent frozen solution in {directory}, rank {rank}")
                    durations.append(metrics["seconds"])
                    text = (directory / f"rank_{rank}.log").read_text()
                    records = re.findall(r"^RAR_QUMOND_FFT_SETUP_V1\s+\d+\s+(\S+)$", text, re.MULTILINE)
                    if len(records) != wanted:
                        raise ValueError(f"Unexpected setup count in {directory}, rank {rank}")
                    setups.append(sum(map(float, records)))
                timings[method] = dict(seconds=max(durations), fft_setup_seconds=max(setups), fft_setups_per_rank=wanted)
                history = [line.split()[-2:] for line in (directory / "rank_0.log").read_text().splitlines()
                           if "True residual and iterations" in line]
                histories.append(history)

            baseline, shared = (root / f"{layout}-{repeat}-{m}" for m in ("separate", "shared"))
            maximum, scale = np.zeros(13), np.zeros(13)
            for rank in range(ranks):
                filename = f"gas64.{ranks}.{rank}.out"
                ida, a = read_metrics(baseline / filename)
                idb, b = read_metrics(shared / filename)
                np.testing.assert_array_equal(ida, idb)
                # The three QUMOND force components and the QUMOND potential
                # pass through the second solve. All other fields match exactly.
                unchanged = [0, 1, 2, 3, 4, 5, 6, 7, 9]
                np.testing.assert_array_equal(a[:, unchanged], b[:, unchanged])
                maximum = np.maximum(maximum, np.max(abs(b - a), axis=0))
                scale = np.maximum(scale, np.max(abs(a), axis=0))
            relative = maximum / np.maximum(scale, np.finfo(float).tiny)
            if np.any(relative > roundoff):
                raise ValueError(f"QUMOND resolution changed on {layout}: {relative}")
            if any(len(history) != 2 for history in histories):
                raise ValueError(f"Expected two residual records on {layout}")
            for reference, candidate in zip(*histories, strict=True):
                if int(reference[1]) != int(candidate[1]) or abs(float(reference[0]) - float(candidate[0])) > roundoff:
                    raise ValueError(f"Different convergence history on {layout}")
            rows.append(dict(timings=timings, residuals_and_iterations=histories,
                             max_relative_q_potential=float(relative[8]),
                             max_relative_q_force=float(max(relative[10:13]))))
        result[layout] = dict(ranks=ranks, repeats=rows)
    return dict(roundoff_limit=roundoff, residual_limit=residual_tolerance, layouts=result)


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, allow_nan=False))
