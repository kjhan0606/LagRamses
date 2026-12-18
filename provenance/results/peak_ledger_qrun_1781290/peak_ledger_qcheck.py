"""Read per-rank QUMOND records, including genuinely empty partitions."""
import json
import math
import re
from pathlib import Path

from peak_ledger_check import audit

summary = json.loads(Path("summary.json").read_text())
baseline = json.loads(Path("baseline.json").read_text())
for key in ("leaves", "final_leaves", "completed_steps", "stars", "sinks", "regrids", "timesteps"):
    assert summary[key] == baseline[key], key
assert math.isclose(summary["final_scale_factor"], baseline["final_scale_factor"], rel_tol=1e-12)
assert abs(summary["gas_mass"] - 1) < 1e-5
logs = [Path(f"rank_{rank}.log").read_text() for rank in range(16)]
initial = logs[0].split("Starting time integration")[0]
grids = {int(l): int(n) for l,n in re.findall(r"Level\s+(\d+) has\s+(\d+) grids", initial) if int(l)>=8}
assert set(grids)==set(range(8,15))
levels = {lev: audit(lev,16) for lev in range(9,15)}
counts, empty, stages = {}, set(), {}
changed = 0
for rank, log in enumerate(logs, 1):
    for line in log.splitlines():
        if line.startswith(("AMR_EMPTY ", "AMR_LEDGER ")):
            kind, cpu, lev, *data = line.split()
            key = (rank,int(lev))
            assert int(cpu)==rank and key not in counts
            if kind=="AMR_EMPTY":
                assert not data
                empty.add(key)
                counts[key]=(0,0)
                continue
            n,nf,activations,cfl,rho,eint,passive=data
            assert (0 < float(cfl) < 1 if int(n) else float(cfl)==0 and int(nf)==0)
            assert min(float(rho),float(eint))>0 and float(passive)>=0
            counts[key]=(int(n),int(nf))
            changed+=int(activations)
        if line.startswith("PEAK_EINT_STAGE "):
            _,cpu,step,lev,s,n,bad,worst,low,loss=line.split()
            k=(rank,int(lev),int(s))
            assert k not in stages and int(cpu)==rank and int(bad)==0 and float(loss)==0
            assert math.isfinite(float(low)) and float(low)>0
            stages[k]=int(n)
assert set(counts)=={(r,l) for r in range(1,17) for l in grids}
assert stages=={(r,l,s):v[0] for (r,l),v in counts.items() for s in range(7 if l==8 else 6)}
for l,n in grids.items():
    assert sum(counts[r,l][0] for r in range(1,17)) == 8*n-grids.get(l+1,0)
    assert sum(counts[r,l][1] for r in range(1,17)) == (levels[l]["subfaces"] if l>8 else 0)
assert sum(v[0] for v in counts.values()) == summary["leaves"]
print(json.dumps(dict(empty=sorted(empty), changed_evaluations=changed, levels=levels,
    subfaces=sum(x["subfaces"] for x in levels.values()), remote=sum(x["remote"] for x in levels.values()),
    max_scaled_error=max(x["max_scaled_error"] for x in levels.values())), indent=2, allow_nan=False))
