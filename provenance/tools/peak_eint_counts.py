"""Count rank-local negative internal energy reports without inferring unlogged times."""
import json
from pathlib import Path
import re

pattern = re.compile(r"DIAG rank=\s*(\d+) godunov\+sync lev=\s*8 eint_min=\s*(\S+) neg=\s*(\d+) d=\s*(\S+)")


def audit(root):
    report = json.loads((root/"summary.json").read_text())
    steps = report["steps"]
    cells = 256**3
    assert report["leaves"] == cells
    assert len(list(root.glob("rank_*.log"))) == 8
    result = []
    synchronized = [0]*steps
    rank_one = {}
    for i in range(8):
        text = (root/f"rank_{i}.log").read_text()
        rows = list(pattern.finditer(text))
        assert text.count("godunov+sync") == len(rows) <= steps
        counts = []
        for match in rows:
            rank, low, num, density = match.groups()
            assert int(rank)==i+1 and float(low)<0 and float(density)>0 and 0<int(num)<=cells
            counts.append(int(num))
        if i == 0:
            before = list(re.finditer(r"RAR_GLOBAL_INVENTORY_V1before_cooling\s+(\d+)",text))
            starts = list(re.finditer(r"Fine step=\s*(\d+)",text))
            assert [int(m[1]) for m in before] == list(range(steps))
            assert [int(m[1]) for m in starts[:steps]] == list(range(steps))
            for match, count in zip(rows, counts, strict=True):
                step, = [j for j in range(steps) if starts[j].start()<match.start()<before[j].start()]
                assert step not in rank_one
                rank_one[step]=count
        if len(rows)==steps:
            synchronized = [a+b for a,b in zip(synchronized,counts,strict=True)]
        result.append(dict(rank=i+1, reports=len(counts), events=sum(counts), peak=max(counts,default=0),
                           minimum=min((float(m[2]) for m in rows),default=None)))
    total = sum(r["events"] for r in result)
    lo, hi = max(r["reports"] for r in result),min(steps,sum(r["reports"] for r in result))
    return dict(steps=steps,negative_cell_updates=total,fraction=total/(steps*cells),
                affected_steps_bounds=[lo,hi],rank_one_by_step=rank_one,ranks=result,
                global_step_counts=synchronized if all(r["reports"]==steps for r in result) else None,
                no_negative_reports=(total==0))


print(json.dumps({k:audit(Path(k)) for k in ("l","lfine","ltight") if Path(k).exists()},indent=2,allow_nan=False))
