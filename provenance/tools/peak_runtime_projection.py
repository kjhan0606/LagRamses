"""Freeze completed coarse steps only. Estimate cost under explicit clock scenarios."""
import csv
import hashlib
import json
import math
import re
import statistics
from datetime import datetime, timezone
from pathlib import Path

from scipy.integrate import quad

runs = {
    "peak_dual_segment_1777535": (8, 161),
    "peak_dual_newton_1778799": (0, 161),
    "peak_reference_epoch_1781089": (0, 621),
    "peak_dual_series_1782177": (0, 9),
}
cap = 0.0425
timing = re.compile(r"Time elapsed since last coarse step:\s*([0-9.]+) s")
report = {"utc": datetime.now(timezone.utc).isoformat(), "runs": {}}


def record(block, key, n):
    head, data = block.split("RAR_" + key + "_V1")
    return list(map(float, data.split(None, n)[:n]))


def measure(name, start, stop, writer):
    root = Path("/gpfs/kjhan/RAR_QUMOND/runs") / name
    log = (root / "rank_0.log").read_bytes().decode("latin1")
    offset = 0
    times, iterations = [], []
    for step, match in enumerate(timing.finditer(log), start):
        block = log[offset:match.start()]
        offset = match.end()
        i, t, dt, _, leaves = record(block, "QUMOND_EVOLVE_BEGIN", 5)
        j, s, end, delta = record(block, "QUMOND_EVOLVE_END", 4)
        k, a = map(float, re.findall(r"RAR_GLOBAL_INVENTORY_V1\s*after_native_birth\s+(\d+)\s+(\S+)", block)[0])
        assert i == j == k == step and step < stop and t == s and dt == delta == cap
        assert abs(t + dt - end) < 1e-10
        if times:
            assert abs(t - prev) < 1e-10 and a > last_a
        else:
            origin = t - start * cap
        prev, last_a = end, a
        pubs = [p.split(None, 5) for p in block.split("RAR_QUMOND_PUBLICATION_V1")[1:]]
        assert any(abs(float(p[1]) - end) < 1e-10 for p in pubs)
        counts = [sum(int(p[index]) for p in pubs) for index in (3, 4)]
        times.append(float(match[1]))
        iterations.append(sum(counts))
        writer.writerow([name, step, t, end, dt, a, int(leaves), *counts, times[-1]])
    assert len(times) >= 2 and min(times) > 0
    typical = statistics.median(times[1:])
    return dict(prefix_bytes=offset, sha256=hashlib.sha256(log[:offset].encode("latin1")).hexdigest(),
                completed=len(times), next_step=start+len(times), stop=stop, first_s=times[0],
                median_s=typical, median_iters=statistics.median(iterations[1:]),
                remaining_h=(stop-start-len(times))*typical/3600, z=1/a-1, tau0=origin)


def density(a, speed):
    # Flat baryon + Lambda clock. Assume L14 effective wave speed from z=3.
    clock = a**(-1.5) / math.sqrt(.0493017 + .9506983*a**3)
    inverse_cfl = a * speed * 2**14 / (100 * 100 * .4) if a >= .25 else 0
    return clock * max(1/cap, inverse_cfl)


if __name__ == "__main__":
    with open("steps.tsv", "w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("run step start end dt a leaves iter1 iter2 wall_s".split())
        for name, limits in runs.items():
            report["runs"][name] = measure(name, *limits, writer)

    pilot = report["runs"]["peak_dual_segment_1777535"]
    assert all(abs(row["tau0"]-pilot["tau0"]) < 1e-9 for row in report["runs"].values())

    scenarios = []
    for z in (49, 9, 3, 0):
        for speed in ((0, 100, 200) if z == 0 else (0,)):
            count = quad(density, .01, 1/(1+z), args=(speed,), points=[.25] if z == 0 else [])[0]
            if z == 0 and speed == 0:
                assert abs(count + pilot["tau0"]/cap) < .1
            steps = math.ceil(count)
            scenarios.append(dict(z=z, wave_kms=speed, steps=steps, pilot_days=steps*pilot["median_s"]/86400))
    assert scenarios[0]["steps"] == 621
    report["scenarios"] = scenarios
    print(json.dumps(report, indent=2, allow_nan=False))
