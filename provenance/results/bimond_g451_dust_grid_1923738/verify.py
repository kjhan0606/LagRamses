"""Check the recorded G451 mode count, transfer comparison and normalization."""
from itertools import product
import json
import math
from pathlib import Path

assert __debug__
r = json.loads(Path("comparison.json").read_text())
k2 = [sum(x*x for x in v) for v in product(range(-8,9),repeat=3)]
sphere = [n for n in k2 if 0<n<=64]
assert len(sphere)==2*r["modes"]==2108 and len(set(sphere))==r["shells"]==54
assert r["mesh"]==32 and r["vacuum"]==0.
assert r["normalization"]=="regular common and relative endpoint counts 1e-14 per unit noise"
a,b,c = r["aexp"]
assert a==.01 and c==.011699877790578905 and math.isclose(a*c,b*b,rel_tol=1.e-14)
assert len(r["ordinary_twin_relative_rms"])==2
for name,values in zip(("ordinary","twin"),r["ordinary_twin_relative_rms"]):
    assert len(values)==10 and all(0<=v<=1.e-9 for v in values)
    print(name,"max relative rms",max(values))
errors = r["errors"]
assert set(errors)=={"full_mesh_rms","direct_sum_rms","split_mesh_rms","split_state_max",
                    "final_difference_max","continuity_max"}
assert all(0<=e<=1.e-9 for e in errors.values())
assert max(map(max,r["ordinary_twin_relative_rms"]))==errors["full_mesh_rms"]
# At x>600 the log(1-exp(-2x)) term in log(sinh(x)) is negligible.
for j,gain in zip((1,8),r["log10_relative_growth"],strict=True):
    x0 = 4*math.pi*j*299792.458*math.sqrt(a/.0493017)/2500.
    assert x0>600
    ratio = math.sqrt(c/a)
    estimate = (x0*(ratio-1)-math.log(ratio))/math.log(10)
    assert math.isclose(estimate,gain,rel_tol=1.e-12)
    print(j,"log10 growth",gain,"log10 starting response per unit noise",-14-gain)
assert Path("COMPLETE").read_text().strip()=="BIMOND_DUST_GRID_VERIFIED"
assert Path("revisions.txt").read_text().splitlines()==[Path("revision.txt").read_text().strip(),
                                                      "8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e"]
assert Path("tests.txt").read_text().rstrip().endswith("OK")
assert "Ran 24 tests" in Path("tests.txt").read_text()
