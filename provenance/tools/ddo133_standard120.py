"""Keep the six validated domains separate from the failed 64 arcsec extension."""
import sys
from pathlib import Path
import numpy as np
from ddo133_duration import collect
from ddo133_tracer import run, RESULTS, write_csv

base,out=map(Path,sys.argv[1:])
run(base,out,blocks=12)
new=collect(out/"rings.csv")
old=collect(RESULTS/"ddo133_tracer_1754110/products/rings.csv")
assert len(new)==72 and len(old)==18
for key,x in old.items():
    np.testing.assert_allclose(new[key],x,rtol=0,atol=1e-10)
rows=[]
for time in range(10,121,10):
    def vec(mesh="fine",pad=0,step=1):
        q,d,linear=new[mesh,pad,step,time]
        return np.stack([q-d,q-d-linear])
    medium=vec()
    high=vec(step=.5)
    for cut in (0,1):
        for i,name in enumerate(("contrast","nonlinear")):
            def norm(a):
                return np.linalg.norm(a[i,cut:6-cut])
            rows.append(dict(myr=time,rings=6-2*cut,kind=name,finest=norm(high),
                gas=norm(high-medium),wall=norm(vec(pad=12)-medium),
                gravity=norm(vec("base")-medium),box=norm(vec("base")-vec("wide"))))
write_csv(out/"sensitivity.csv",rows)
