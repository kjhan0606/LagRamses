"""Compare ten full updates with the original records and inspect one frozen stencil."""
import json
import math
import sys
from pathlib import Path

tests=[]
errors={'PEAK_EINT_STAGE':0.,'PEAK_WORK':0.}
for rank in range(8):
    name=f"rank_{rank}.log"
    log=Path(name).read_text()
    def records(s):
        return [r.split() for r in s.splitlines() if r.startswith(("PEAK_EINT_STAGE ","PEAK_WORK "))]
    actual=records(log)
    prior=records((Path("ref")/name).read_text())[:70]
    assert len(actual)==len(prior)==70
    for a,b in zip(actual,prior,strict=True):
        offset=8 if a[0]=="PEAK_EINT_STAGE" else 3
        assert a[:offset]==b[:offset] and len(a)==len(b)==(10 if offset==8 else 7)
        for u,v in zip(map(float,a[offset:]),map(float,b[offset:]),strict=True):
            assert math.isfinite(u) and math.isfinite(v) and math.isclose(u,v,rel_tol=1e-8,abs_tol=0.)
            if v:
                errors[a[0]]=max(errors[a[0]],abs(u-v)/abs(v))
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
if sys.argv[1:]==["neighbours"]:
    rows=Path("faces.txt").read_text().splitlines()
    assert len(rows)%7==0 and 4<=len(rows)//7<=7
    cells=set()
    for start in range(0,len(rows),7):
        row=rows[start].split()
        assert row[0]=="CELL" and len(row)==27
        cells.add(tuple(map(int,row[1:4])))
        for line in rows[start+1:start+7]:
            assert line.startswith("FACE ") and len(line.split())==42
    assert (0,0,0) in cells and len(cells)==len(rows)//7
    print(json.dumps(dict(cells=sorted(cells),max_relative_change=errors),indent=2,allow_nan=False))
    sys.exit(0)
assert len(tests)==10
assert math.isclose(tests[5]["after"],-1.1749403976822945e-14,abs_tol=1e-22)
print(json.dumps(dict(tests=tests,max_relative_change=errors),indent=2,allow_nan=False))
