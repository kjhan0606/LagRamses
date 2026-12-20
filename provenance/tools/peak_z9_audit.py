"""Uniform mesh only. Measure flux and first kick before cooling and check endpoint thermal invariance."""
from decimal import Decimal, getcontext
import json
import math
import sys
from pathlib import Path

import numpy as np
from g434_qumond_parent_target import audit

mode = sys.argv[1] if len(sys.argv) > 1 else "gate"
steps = {"gate": 2, "target": 621, "parent9": 1448}[mode]
precision = sys.argv[2] if len(sys.argv)>2 else "original"
assert precision in ("original", "wide", "diagnose_failed_parent")
wide = precision=="wide"
getcontext().prec = 60
assert precision!="diagnose_failed_parent" or mode=="parent9"
summary = audit(Path("rank_0.log"), mode)
assert summary["steps"] == steps and math.isclose(summary["min_dt"], .0425)
report = []
logs = []
limits = np.array([1e-11,1e-16,1e-16,1e-16,1e-21])
for rank in range(16):
    rows = {name: [] for name in ("PEAK_LIMIT", "PEAK_EINT_STAGE", "PEAK_TOTAL", "PEAK_WORK")}
    if wide:
        rows.update(WIDE_TOTAL=[], WIDE_WORK=[])
    with Path(f"rank_{rank}.log").open() as stream:
        for line in stream:
            if line.startswith(("PEAK_", "WIDE_")):
                parts = line.split()
                if parts[0] in rows:
                    rows[parts[0]].append(parts)
    logs.append(rows)
for step in range(steps):
    cells = changed = 0
    peak = 0
    minima = np.full(7, np.inf)
    balance = [0]*114
    budgets = []
    precise = []
    energies_before = []
    for rank in range(16):
        log = logs[rank]

        def records(tag, count):
            lines = log[tag]
            assert len(lines) == steps*count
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
        energies_before.append(float(totals[0][-1]))
        if wide:
            old, new = records("WIDE_TOTAL",2)
            impulse, = records("WIDE_WORK",1)
            assert (old[0],new[0])==("0","3") and len(impulse)==4
            assert len(old)==len(new)==6
            precise.append([Decimal(y)-Decimal(x)-Decimal(k) for x,y,k in
                            zip(old[1:],new[1:],["0",*impulse],strict=True)])
    residual = np.array([math.fsum(x)/cells for x in zip(*budgets, strict=True)])
    assert cells == 256**3 and not any(balance)
    measured = residual
    if wide:
        measured = np.array([float(sum(xs)/cells) for xs in zip(*precise,strict=True)])
    if precision!="diagnose_failed_parent":
        assert np.all(np.abs(measured)<limits), (step,measured)
    report.append(dict(changed=changed, peak=peak, minima=minima.tolist(), residual=measured.tolist(),
                       binary64=residual.tolist(), energy_before=math.fsum(energies_before)/cells))
if precision!="original":
    base = np.array([r["binary64"] for r in report])
    values = np.array([r["residual"] for r in report])
    energy = np.array([r["energy_before"] for r in report])
    assert np.all(energy>0)
    bad = np.flatnonzero((np.abs(base)>=limits).any(axis=1))
    if precision=="diagnose_failed_parent":
        assert bad.size and np.all(np.abs(base[bad[0],4]+1.08714312e-21)<1e-29)
    stats = dict(precision=precision, steps=steps, limits=limits.tolist(),
                 binary64_failed_steps=len(bad), first_failed=int(bad[0]) if bad.size else None,
                 binary64_exceedances=(np.abs(base)>=limits).sum(axis=0).tolist(),
                 binary64_max=np.abs(base).max(axis=0).tolist(),
                 binary64_worst_energy_step=int(np.abs(base[:,4]).argmax()),
                 binary64_worst_relative_energy=float(np.max(abs(base[:,4])/energy)),
                 maximum=np.abs(values).max(axis=0).tolist(),
                 worst_relative_energy=float(np.max(abs(values[:,4])/energy)),
                 maximum_difference=np.abs(values-base).max(axis=0).tolist(),
                 stage_minima=np.min([r['minima'] for r in report],axis=0).tolist())
    Path("precision.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")
    if precision=="diagnose_failed_parent":
        raise SystemExit(3)
summary["transport"] = report
print(json.dumps(summary, indent=2, allow_nan=False))
