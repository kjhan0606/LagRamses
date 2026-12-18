import json
from pathlib import Path
import re
import math

totals = {}
stages = (0, 1, 3, 4, 5)
for rank in range(8):
    log = Path(f"rank_{rank}.log").read_text()
    rows = [line.split() for line in log.splitlines() if line.startswith("PEAK_EINT_STAGE")]
    assert len(rows)==2*len(stages)
    for i,row in enumerate(rows):
        pe,step,level,stage,count,bad,worst = map(int,row[1:8])
        low, deficit = map(float,row[8:])
        assert (pe,step,level,stage)==(rank+1,i//len(stages),8,stages[i%len(stages)])
        assert math.isfinite(low) and math.isfinite(deficit) and deficit>=0
        assert 0<=bad<=count and (low<0)==(bad>0)==(deficit>0)
        entry = totals.setdefault(f"{step}_{stage}",dict(n=0,negative=0,minimum=1e30,deficit=0.))
        entry["n"]+=count
        entry["negative"]+=bad
        entry["minimum"]=min(entry["minimum"],low)
        entry["deficit"]+=deficit/256**3
    pattern=r"godunov\+sync lev=\s*8 eint_min=\s*(\S+) neg=\s*(\d+)"
    assert re.findall(pattern,log)==re.findall(pattern,Path(f"ref/rank_{rank}.log").read_text())[:2]
assert all(r["n"]==256**3 for r in totals.values())
for i,n in enumerate((73232,534095)):
    assert totals[f"{i}_4"]["negative"]==n
print(json.dumps(totals,indent=2,allow_nan=False))
