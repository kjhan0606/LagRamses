"""Conservative one-shot checkpoint decision from the existing coarse-step log."""
import math
import re
import sys
from pathlib import Path


def decide(log, remaining):
    steps = [(int(n), float(a)) for n, a in re.findall(
        r'Fine step=\s*(\d+)[^\n]*?\ba=\s*([0-9.Ee+-]+)', log)]
    durations = [float(v) for v in re.findall(
        r'Time elapsed since last coarse step:\s*([0-9.Ee+-]+)', log)]
    if len(steps) < 9 or len(durations) < 8 or not math.isfinite(remaining):
        return False, 'insufficient completed-step timing or invalid remaining time'
    steps, durations = steps[-9:], durations[-8:]
    if any(steps[i + 1][0] != steps[i][0] + 1 for i in range(8)):
        return False, 'nonconsecutive recent coarse steps'
    da = [steps[i + 1][1] - steps[i][1] for i in range(8)]
    if not all(math.isfinite(x) and 0 < x < 0.01 for x in da):
        return False, 'invalid or nonincreasing recent scale factors'
    if not all(math.isfinite(x) and 60 <= x <= 7200 for x in durations):
        return False, 'invalid recent coarse-step timings'
    a = steps[-1][1]
    if not 0 < a < 0.020 or remaining < 2 * max(durations) + 1800:
        return False, 'target reached, invalid scale factor, or insufficient dump time'
    # Assume twice the recent fastest da/dt and allow two unlogged steps.
    optimistic_growth = 2 * (max(da) + 1e-5) * (remaining / min(durations) + 2)
    if 0.020 - a <= optimistic_growth:
        return False, f'target might still be reached: a={a:g}, margin={optimistic_growth:g}'
    return True, f'target unlikely within allocation: a={a:g}, margin={optimistic_growth:g}, remaining={remaining:g}s'


if __name__ == '__main__':
    allowed, message = decide(Path(sys.argv[1]).read_text(), float(sys.argv[2]))
    print(message)
    raise SystemExit(0 if allowed else 1)
