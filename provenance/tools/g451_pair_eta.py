"""Project remaining integration time from completed RAMSES coarse updates."""
import json
import math
import re
from pathlib import Path
from statistics import median
import sys

from scipy.integrate import quad
from zoom_checkpoint_outlook import CLOCK

FINE = re.compile(rb"Fine step=\s*(\d+)\s+t=\s*(\S+)")


def estimate(run, info, summary):
    fields = dict(line.strip().split("=", 1) for line in info.read_text().splitlines() if "=" in line)
    fields = {k.strip(): v.strip() for k, v in fields.items()}
    a = float(fields["aexp"])
    last = int(fields["nstep_coarse"])
    if last != summary["step"] or not math.isclose(a, summary["aexp"], rel_tol=1e-11):
        raise ValueError("Snapshot header and checked inventory disagree")
    omega_m, omega_l, omega_k = (float(fields[k]) for k in ("omega_m","omega_l","omega_k"))
    steps = {}
    elapsed = None
    with (run / "rank_0.log").open("rb") as stream:
        for line in stream:
            clock = CLOCK.search(line)
            if clock:
                elapsed = float(clock[1])
            fine = FINE.search(line)
            if fine and elapsed is not None:
                index = int(fine[1])
                if index in steps:
                    raise ValueError(f"Duplicate coarse time at step {index}")
                steps[index] = (float(fine[2]), elapsed)
                elapsed = None
    if not math.isclose(steps[last][0], float(fields["time"]), abs_tol=.0006):
        raise ValueError("Log and snapshot correspond to different simulation times")
    windows = {}
    for window in (4, 12):
        increments = []
        for step in range(last-window+1, last+1):
            t0, w0 = steps[step-1]
            t1, w1 = steps[step]
            if t1 <= t0 or w1 <= w0:
                raise ValueError("Nonmonotonic simulation clock")
            increments.append((t1-t0,w1-w0))
        rate = sum(dw for _,dw in increments)/sum(dt for dt,_ in increments)
        hours = {}
        for z in (49,39,29,24,19,9,0):
            end = 1/(1+z)
            if end > a:
                remaining, _ = quad(lambda x: 1/math.sqrt(x**3*(omega_m+omega_k*x+omega_l*x**3)), a,end)
                hours[z] = remaining*rate/3600
        windows[window] = dict(median_seconds_per_step=median(dw for _,dw in increments),
                               wall_seconds_per_supercomoving_unit=rate, remaining_run_hours=hours)
    return dict(snapshot=str(info), aexp=a, step=last, active_stars=summary["active_stars"],
                new_star_births_cumulative=summary["cumulative_births"], windows=windows)


if __name__ == "__main__":
    result = {}
    for model, args in (("q", sys.argv[1:4]), ("l", sys.argv[4:7])):
        run, info, summary = map(Path, args)
        result[model] = estimate(run,info,json.loads(summary.read_text()))
    if not math.isclose(result["q"]["aexp"],result["l"]["aexp"],rel_tol=1e-11):
        raise ValueError("The two epochs differ")
    print(json.dumps(result,indent=2,allow_nan=False))
