import json
from pathlib import Path
import re
import math
import sys

slope = int(sys.argv[1]) if len(sys.argv)>1 else 1
assert slope in (0,1)
mode = sys.argv[2] if len(sys.argv)>2 else "baseline"
assert mode in ("baseline","no_predictor","work_shadow","coupled","work_epoch","limited_pilot")
match_reference = mode in ("baseline","work_shadow") and slope==1

totals = {}
steps = {"work_epoch": 28, "limited_pilot": 10}.get(mode, 2)
if len(sys.argv) > 3:
    assert mode == "work_epoch" and len(sys.argv) == 4
    steps = int(sys.argv[3])
    assert steps == 28 or 54 <= steps <= 58 or 109 <= steps <= 115 or 360 <= steps <= 511
impulses = [[] for _ in range(steps)]
stages = tuple(range(6)) if mode in ("work_shadow","coupled","work_epoch","limited_pilot") else (0, 1, 3, 4, 5)
for rank in range(8):
    log = Path(f"rank_{rank}.log").read_text()
    rows = [line.split() for line in log.splitlines() if line.startswith("PEAK_EINT_STAGE")]
    assert len(rows)==steps*len(stages)
    if mode=="no_predictor":
        control = Path(f"control/rank_{rank}.log").read_text()
        first = next(x.split() for x in control.splitlines() if x.startswith("PEAK_EINT_STAGE"))
        assert rows[0]==first
    if mode=="work_shadow":
        control = Path(f"control/rank_{rank}.log").read_text()
        prior = [x.split() for x in control.splitlines() if x.startswith("PEAK_EINT_STAGE")]
        assert [row for row in rows if row[4]!="2"]==prior
    if mode in ("coupled","work_epoch","limited_pilot"):
        shadow = Path(f"shadow/rank_{rank}.log").read_text()
        prior = [x.split() for x in shadow.splitlines() if x.startswith("PEAK_EINT_STAGE")]
        if mode=="coupled":
            assert rows[:3]==prior[:3]
        else:
            assert rows[0][1:7]==prior[0][1:7]
        kicks = [x.split() for x in log.splitlines() if x.startswith("PEAK_WORK ")]
        assert len(kicks)==steps
        for step,kick in enumerate(kicks):
            assert len(kick)==7 and list(map(int,kick[1:3]))==[rank+1,step]
            impulses[step].append(list(map(float,kick[3:])))
            predicted,committed = rows[6*step+2:6*step+4]
            assert predicted[5:7]==committed[5:7]
            for a,b in zip(predicted[8:],committed[8:]):
                assert math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-22)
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
if mode in ("coupled","work_epoch","limited_pilot"):
    root = Path("rank_0.log").read_text()
    records = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+",root)
    budgets = []
    for step,parts in enumerate(impulses):
        i=8*step
        assert records[i+1:i+4:2]==["before_stellar_transport","after_stellar_transport"]
        before,after = [list(map(float,records[k].split()[:8])) for k in (i+2,i+4)]
        source = [0.] + [math.fsum(x)/256**3 for x in zip(*parts)]
        residual = [b-a-g for a,b,g in zip(before[3:],after[3:],source)]
        assert all(abs(x)<tol for x,tol in zip(residual,[1e-11,1e-16,1e-16,1e-16,1e-21])),residual
        budgets.append(dict(mass_momentum_energy_source=source,residual=residual))
    totals["budgets"]=budgets
    totals["positive_after_kicks"]=all(totals[f"{step}_{stage}"]["minimum"]>0
                                        for step in range(steps) for stage in (0,2,3,4,5))
print(json.dumps(totals,indent=2,allow_nan=False))
