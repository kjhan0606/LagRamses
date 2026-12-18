import json
from pathlib import Path
import re
import math
import sys

slope = int(sys.argv[1]) if len(sys.argv)>1 else 1
assert slope in (0,1)
mode = sys.argv[2] if len(sys.argv)>2 else "baseline"
assert mode in ("baseline","no_predictor","work_shadow")
match_reference = mode in ("baseline","work_shadow") and slope==1

totals = {}
stages = tuple(range(6)) if mode=="work_shadow" else (0, 1, 3, 4, 5)
for rank in range(8):
    log = Path(f"rank_{rank}.log").read_text()
    rows = [line.split() for line in log.splitlines() if line.startswith("PEAK_EINT_STAGE")]
    assert len(rows)==2*len(stages)
    if mode=="no_predictor":
        control = Path(f"control/rank_{rank}.log").read_text()
        first = next(x.split() for x in control.splitlines() if x.startswith("PEAK_EINT_STAGE"))
        assert rows[0]==first
    if mode=="work_shadow":
        control = Path(f"control/rank_{rank}.log").read_text()
        prior = [x.split() for x in control.splitlines() if x.startswith("PEAK_EINT_STAGE")]
        assert [row for row in rows if row[4]!="2"]==prior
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
    alerts = [(float(low),int(n)) for low,n in re.findall(pattern,log)]
    expected = [(float(r[8]),int(r[6])) for r in rows if r[4]=="4" and int(r[6])]
    assert len(alerts)==len(expected)
    for (x,n),(y,m) in zip(alerts,expected):
        assert n==m and math.isclose(x,y,rel_tol=0.00051)
    if match_reference:
        assert re.findall(pattern,log)==re.findall(pattern,Path(f"ref/rank_{rank}.log").read_text())[:2]
assert all(r["n"]==256**3 for r in totals.values())
for i,n in enumerate((73232,534095)):
    if match_reference:
        assert totals[f"{i}_4"]["negative"]==n
print(json.dumps(totals,indent=2,allow_nan=False))
