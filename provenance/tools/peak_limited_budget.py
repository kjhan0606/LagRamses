"""Check the fixed-grid gas inventory against the applied gravity work."""
import json
import math
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])
steps = int(sys.argv[2])
if steps not in (2, 10):
    raise ValueError("Unexpected step count")
impulses = [[] for _ in range(steps)]
for rank in range(8):
    lines = (root / f"rank_{rank}.log").read_text().splitlines()
    records = [line.split() for line in lines if line.startswith("PEAK_WORK ")]
    if len(records) != steps:
        raise ValueError(f"Rank {rank} has {len(records)} gravity-work records")
    for step, record in enumerate(records):
        if len(record) != 7 or tuple(map(int, record[1:3])) != (rank + 1, step):
            raise ValueError(f"Bad work record on rank {rank}, step {step}")
        values = list(map(float, record[3:]))
        if not all(map(math.isfinite, values)):
            raise ValueError("Non-finite gravity source")
        impulses[step].append(values)

log = (root / "rank_0.log").read_text()
records = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
if len(records) != 8 * steps + 1:
    raise ValueError("Unexpected number of global inventories")
limits = (1e-11, 1e-16, 1e-16, 1e-16, 1e-21)
budgets = []
for step in range(steps):
    index = 8 * step
    if records[index+1:index+8:2] != [
        "before_stellar_transport", "after_stellar_transport",
        "before_cooling", "after_cooling",
    ]:
        raise ValueError(f"Unexpected inventory order at step {step}")
    before, after = [list(map(float, records[k].split()[:8])) for k in (index+2, index+4)]
    if len(before) != 8 or len(after) != 8 or int(before[0]) != step or int(after[0]) != step:
        raise ValueError(f"Invalid inventory at step {step}")
    if not all(map(math.isfinite, before + after)):
        raise ValueError("Non-finite inventory")
    source = [0.0] + [math.fsum(values) / 256**3 for values in zip(*impulses[step], strict=True)]
    residual = [end - start - supplied for start, end, supplied in zip(before[3:], after[3:], source, strict=True)]
    if not all(abs(value) < limit for value, limit in zip(residual, limits, strict=True)):
        raise ValueError(f"Source-subtracted budget failure at step {step}: {residual}")
    budgets.append({"step": step, "source": source, "residual": residual})
print(json.dumps({"parent": str(root), "steps": steps, "limits": limits,
                  "maximum_absolute_residual": [max(abs(row["residual"][i]) for row in budgets) for i in range(5)],
                  "budgets": budgets,
                  "scope": "Transport plus first gravity kick. Not total cosmological energy conservation."},
                 indent=2, allow_nan=False))
