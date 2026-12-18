"""Verify both HLLC stage records and compare with the uninstrumented parent."""
import json
import math
from pathlib import Path
import sys

ref = json.loads(Path(sys.argv[1]).read_text())
actual = json.loads(Path("summary.json").read_text())
assert actual.keys() == ref.keys()
for key, value in ref.items():
    if isinstance(value, float):
        assert math.isclose(value, actual[key], rel_tol=1e-10, abs_tol=1e-16 if "residual" in key else 0), key
    else:
        assert value == actual[key], key

rows = {}
for rank in range(16):
    for line in Path(f"rank_{rank}.log").read_text().splitlines():
        if not line.startswith("RAR_QUMOND_HLLC_V1 "):
            continue
        tokens = line.split()[1:]
        step, lev, owner, stage, leaves, worst, neg, alternate, healed, floors, bad = map(int, tokens[:11])
        assert owner == rank + 1 and lev == 8 and leaves > 0 and worst > 0
        assert not (neg or bad or healed)
        fields = list(map(float, tokens[11:]))
        assert len(fields) == 7 and all(map(math.isfinite, fields)) and min(fields[:2]) > 0
        key = step, rank, stage
        assert key not in rows
        rows[key] = leaves, fields[0], fields[1], floors

assert len(rows) == 64
report = []
for step in range(2):
    stages = [[rows[step, r, s] for r in range(16)] for s in range(2)]
    assert sum(row[0] for row in stages[0]) == 256**3
    for pre, post in zip(*stages):
        assert pre[:2] == post[:2] and pre[3] == post[3]
        assert math.isclose(pre[2], post[2], rel_tol=1e-9)
    report.append(dict(step=step, initial=min(x[1] for x in stages[0]),
                       after_flux=min(x[2] for x in stages[0]),
                       after_kick=min(x[2] for x in stages[1]),
                       below_pressure_floor=sum(x[3] for x in stages[0])))
print(json.dumps(dict(reference_job=1772901, records=len(rows), minima=report), indent=2))
