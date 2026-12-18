"""Uniform mesh only. Measure flux and first kick before cooling and check endpoint thermal invariance."""
import json
import math
from pathlib import Path

import numpy as np
from g434_qumond_parent_target import audit

summary = audit(Path("rank_0.log"), "gate")
assert summary["steps"] == 2 and math.isclose(summary["min_dt"], .0425)
report = []
for step in range(2):
    cells = changed = 0
    peak = 0
    minima = np.full(7, np.inf)
    balance = [0]*114
    budgets = []
    for rank in range(16):
        log = Path(f"rank_{rank}.log").read_text().splitlines()

        def records(tag, count):
            lines = [line.split() for line in log if line.startswith(tag+" ")]
            assert len(lines) == 2*count
            selected = lines[step*count:(step+1)*count]
            assert all(list(map(int, row[1:3])) == [rank+1, step] for row in selected)
            return [row[3:] for row in selected]

        (grids, n, cfl, *words), = records("PEAK_LIMIT", 1)
        cells += 8*int(grids)
        changed += int(n)
        assert 0 <= int(n) <= 24*int(grids) and 0 < float(cfl) < 1
        peak = max(peak, float(cfl))
        balance = [a+int(b) for a, b in zip(balance, words, strict=True)]
        energies = records("PEAK_EINT_STAGE", 7)
        totals = records("PEAK_TOTAL", 7)
        for stage, (row, total) in enumerate(zip(energies, totals, strict=True)):
            assert len(row) == 7 and list(map(int, row[:3])) == [8, stage, 8*int(grids)]
            assert int(total[0]) == stage and len(total) == 6
            assert all(math.isfinite(float(x)) for x in total)
            assert math.isfinite(float(row[5]))
            minima[stage] = min(minima[stage], float(row[5]))
            if stage != 1:
                assert int(row[3]) == 0 and float(row[5]) > 0 and float(row[6]) == 0
        for a, b in ((2, 3), (5, 6)):
            assert math.isclose(float(energies[a][5]), float(energies[b][5]), rel_tol=1e-8, abs_tol=1e-22)
        kick, = records("PEAK_WORK", 1)
        budgets.append([math.fsum([float(y),-float(x),-float(k)]) for x,y,k in
                        zip(totals[0][1:], totals[3][1:], ["0", *kick], strict=True)])
    residual = np.array([math.fsum(x)/cells for x in zip(*budgets, strict=True)])
    assert cells == 256**3 and not any(balance)
    assert np.all(np.abs(residual) < [1e-11,1e-16,1e-16,1e-16,1e-21]), residual
    report.append(dict(changed=changed, peak=peak, minima=minima.tolist(), residual=residual.tolist()))
summary["transport"] = report
print(json.dumps(summary, indent=2, allow_nan=False))
