import math,sys
from pathlib import Path
a,first=map(float,sys.argv[1:3])
if sys.argv[3]=="320":
    previous=float(Path("first_epoch.txt").read_text())
    assert math.isclose(previous,first,rel_tol=1e-11) and first<a
if Path("clock.json").exists():
    import json
    clock = json.loads(Path("clock.json").read_text())
    target = clock["scale_factors"]["320"]
    assert target == clock["scheduled"] and math.isclose(a,target,rel_tol=1.e-11)
    a = target
Path("epoch.txt").write_text(repr(a)+"\n")
