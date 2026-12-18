"""Compare ten full updates with the original records and inspect one frozen stencil."""
import json
import math
from pathlib import Path

tests=[]
for rank in range(8):
    name=f"rank_{rank}.log"
    log=Path(name).read_text()
    def records(s):
        return [r.split() for r in s.splitlines() if r.startswith(("PEAK_EINT_STAGE ","PEAK_WORK "))]
    actual=records(log)
    assert len(actual)==70 and actual==records((Path("ref")/name).read_text())[:70]
    for row in log.splitlines():
        if not row.startswith("PEAK_STENCIL "):
            continue
        assert rank==3
        _,s,it,*values=row.split()
        dt,e0,e1,x,y,z,rem=map(float,values)
        assert all(math.isfinite(float(x)) for x in values)
        assert (int(s),int(it))==divmod(len(tests),5)
        assert e0>0 and rem<=1e-22
        if tests:
            assert dt==tests[0]["dt"]/2**int(it) and e0==tests[0]["before"]
        tests.append(dict(slope=int(s),division=2**int(it),dt=dt,before=e0,after=e1,
                          directional=[x,y,z],quadratic=rem))
    if rank==0:
        assert all(t in log for t in ("Run completed","FFT direct solve DONE","IC/namelist omega_b consistent:"))
assert len(tests)==10
assert math.isclose(tests[5]["after"],-1.1749403976822945e-14,abs_tol=1e-22)
print(json.dumps(tests,indent=2,allow_nan=False))
