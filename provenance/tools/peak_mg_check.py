"""Compare the native gradient at the L14 stopping point to four more V cycles."""
import json
import math
import re
from pathlib import Path

log = Path("run.log").read_text()
expected = [8*int(n) for n in re.findall(r"Level +14 has +([0-9]+) grids",log)]
assert len(expected)==2 and expected[0]== json.loads(Path("summary.json").read_text())["particles_by_initial_level"]["14"]
rows, phases = [], []
for line in log.splitlines():
    if line.startswith("PEAK_MG_RES "):
        step, first, err, r2, init, floor = map(float,line.split()[1:])
        assert all(math.isfinite(x) and x>=0 for x in (err,r2,init,floor))
        assert first>0 and step==first+2*len(phases)
        assert math.isclose(err,math.sqrt(r2/(init+floor)),rel_tol=1e-12)
        if not phases:
            assert err<1.e-4 or r2<floor
        else:
            assert first==phases[0]["step"] and init==phases[0]["initial_squared"]
        phases.append(dict(step=step,error=err,squared=r2,initial_squared=init,
                           floor_squared=floor,relative_pass=err<1.e-4,floor_pass=r2<floor))
    if line.startswith("PEAK_MG_FORCE "):
        n,g2,d2,m2,peak,delta = map(float,line.split()[1:])
        assert len(phases)==3 and n==expected[len(rows)] and g2>0 and peak>0
        assert all(math.isfinite(x) and x>=0 for x in (g2,d2,m2,peak,delta))
        rows.append(dict(cells=int(n),residuals=phases,force_rms=math.sqrt(g2/n),
                         relative_l2=math.sqrt(d2/g2),two_more_relative_l2=math.sqrt(m2/g2),
                         max_change_over_max_force=math.sqrt(delta/peak)))
        phases=[]
assert not phases and len(rows)==2
print(json.dumps(rows,indent=2,allow_nan=False))
