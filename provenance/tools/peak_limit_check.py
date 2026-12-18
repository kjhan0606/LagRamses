"""Audit the fixed-grid limiter before accepting any comparison."""
import json
import math
import sys
from pathlib import Path

steps = int(sys.argv[1])
rows = [dict(changed=0, grids=0, peak=0., balance=[0]*114, bad=[0]*6, minima=[math.inf]*6)
        for _ in range(steps)]
for rank in range(8):
    log = Path(f"rank_{rank}.log").read_text()
    if rank == 0:
        assert all(tag in log for tag in ("Run completed", "FFT direct solve DONE", "IC/namelist omega_b consistent:"))
    limits = [s.split() for s in log.splitlines() if s.startswith("PEAK_LIMIT ")]
    energies = [s.split() for s in log.splitlines() if s.startswith("PEAK_EINT_STAGE ")]
    assert len(limits) == steps and len(energies) == 6*steps
    for t, (stats, row) in enumerate(zip(limits, rows, strict=True)):
        _, cpu, step, grids, changed, peak, *balance = stats
        assert (int(cpu), int(step)) == (rank+1, t)
        assert 0 < float(peak) < 1 and 0 <= int(changed) <= 24*int(grids)
        row["peak"] = max(row["peak"], float(peak))
        row["changed"] += int(changed)
        row["grids"] += int(grids)
        row["balance"] = [a+int(b) for a,b in zip(row["balance"],balance,strict=True)]
        for stage in range(6):
            _, cpu, step, level, s, n, bad, worst, low, deficit = energies[6*t+stage]
            assert tuple(map(int,(cpu,step,level,s,n))) == (rank+1,t,8,stage,8*int(grids))
            assert math.isfinite(float(low)) and math.isfinite(float(deficit))
            row["bad"][stage] += int(bad)
            row["minima"][stage] = min(row["minima"][stage], float(low))
for row in rows:
    row["unbalanced_words"] = sum(x != 0 for x in row.pop("balance"))
    row["fraction"] = row["changed"]/(3*256**3)
print(json.dumps(rows, indent=2, allow_nan=False), flush=True)
for row in rows:
    assert row["grids"]*8 == 256**3 and not row["unbalanced_words"]
    # Stage 1 is a partial update before the gravity work. Stages 2-5 include it.
    assert all(row["minima"][i] > 0 and row["bad"][i] == 0 for i in (0,2,3,4,5))
if sys.argv[2:] == ["--startup"]:
    assert steps == 2
else:
    assert not sys.argv[2:] and any(row["changed"] for row in rows)
