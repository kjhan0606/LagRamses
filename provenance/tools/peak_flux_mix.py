"""Single-cell directional flux replacements on the archived failing stencil."""
from pathlib import Path
import json
import itertools
import numpy as np

def thermal(u):
    assert u[0]>0 and np.isfinite(u).all()
    return float(u[4]-.5*(u[1:4]@u[1:4])/u[0])

logs={}
for line in Path("rank_12.log").read_text().splitlines():
    t=line.split()
    if t[0]!="RAR_QUMOND_FLUX_V1":continue
    step,scheme,substep=map(int,t[1:4])
    if substep!=0 or step<300:continue
    assert float(t[4])==.085 and (step,scheme) not in logs
    logs[step,scheme]=np.array(t[5:],dtype=np.longdouble).reshape(4,5)
assert len(logs)==55
ref={x["step"]:x for x in json.loads(Path('flux.json').read_text())}
result=[]
for step in range(300,311):
    state=logs[step,1][0]
    high=logs[step,1][1:]
    row=dict(step=step+1,initial=thermal(state))
    for m,label in enumerate(('hllc2','hllc1','hllc0','llf0','hllc2_no_predictor_force'),1):
        data=logs[step,m]
        np.testing.assert_array_equal(data[0],state)
        low=data[1:]
        def trial(frac):
            return thermal(state+np.sum(high+(low-high)*np.asarray(frac,dtype=np.longdouble).reshape(-1,1),axis=0))
        np.testing.assert_allclose(trial(1),ref[step][label][0],atol=1.e-24,rtol=1.e-10)
        if m<3 or m>4:continue
        tests={}
        for select in itertools.product((0,1),repeat=3):
            tag=''.join(axis for axis,bit in zip('xyz',select) if bit) or 'none'
            tests[tag]=trial(select)
        # Positive density and internal energy define a convex set in U.
        # Locate the boundary, without using it to alter any update.
        assert trial(1)>0
        left,right=0.,1.
        if trial(0)>0:
            right=0.
        else:
            for _ in range(50):
                mid=(left+right)*.5
                if trial(mid)>0:right=mid
                else:left=mid
            assert trial(left)<=0<trial(right)
        row[label]=dict(axes=tests,minimum_low_order_fraction=right)
    result.append(row)
print(json.dumps(result,indent=2,allow_nan=False))
