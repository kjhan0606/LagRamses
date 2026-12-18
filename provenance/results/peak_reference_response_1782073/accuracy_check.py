"""Sensitivity of z=99 QUMOND accelerations to tightening both linear solves."""
from pathlib import Path
import itertools
import json
import math

lines=Path("rank_0.log").read_text().splitlines()
solve,=[s.split()[1:] for s in lines if s.startswith("Q_ACCURACY_SOLVE ")]
steps=list(map(int,solve[:2]))
rn,rq,tn,tq,balance=map(float,solve[2:])
assert all(0<=n<=1200 for n in steps)
assert all(0<=x<=1e-9 for x in (rn,rq)) and all(0<=x<=1e-10 for x in (tn,tq))
assert 0<=balance<=1e-12
result=dict(extra_iterations=steps,original_residual=[rn,rq],tight_residual=[tn,tq],balance=balance)
a=json.loads(Path("summary.json").read_text())["initial_scale_factor"]
assert math.isclose(a,.01,rel_tol=1e-7)
radius=.001458*.6736*2**14/(100*a)
grid=range(-math.ceil(radius),math.ceil(radius))
expected=sum(sum((i+.5)**2 for i in xyz)<=radius**2 for xyz in itertools.product(grid,repeat=3))
rows=[s.split()[1:] for s in lines if s.startswith("Q_ACCURACY_FORCE ")]
assert len(rows)==2
for idx,(name,count) in enumerate([("level14",30114000),("sphere_1458_pc",expected)],1):
    region,n,g2,d2,c2,e2=map(float,rows[idx-1])
    assert region==idx and n==count
    assert all(math.isfinite(x) and x>=0 for x in (g2,d2,c2,e2))
    assert 0<c2<=g2*1.000001 and e2<=d2*1.000001
    result[name]=dict(cells=count,relative_l2=math.sqrt(d2/g2),centred_relative_l2=math.sqrt(e2/c2),
                      tight_rms_code=math.sqrt(g2/n),tight_centred_rms_code=math.sqrt(c2/n))
print(json.dumps(result,indent=2,allow_nan=False))
