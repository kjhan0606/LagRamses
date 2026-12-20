"""Convert the measured q_PP leaf extrema at the input checkpoint to physical units."""
import json
import math
from pathlib import Path
import sys


def fields(path):
    return {k.strip(): v.strip() for line in Path(path).read_text().splitlines()
            if line.count("=")==1 for k,v in [line.split("=")]}


def number(v):
    return float(v.replace("d","e").replace("D","E"))


branch = sys.argv[1]
assert branch in ("l","q")
parent = json.loads(Path("parent.json").read_text())
later = sys.argv[2:]==["320"]
segment = later or sys.argv[2:]==["160"]
assert segment or not sys.argv[2:]
if segment:
    data = json.loads(Path("summary.json").read_text())["checkpoint"]
elif branch == "l":
    data = json.loads(Path("summary.json").read_text())["epochs"]["9"]
else:
    data = parent["checkpoint"]
cfg = fields("effective.nml")
meta = fields("output_00003/info_00003.txt" if later else "output_00002/info_00002.txt" if segment else "output_00001/info_00001.txt")
a,h,ob,om,dens,length,time = [number(meta[k]) for k in ("aexp","H0","omega_b","omega_m","unit_d","unit_l","unit_t")]
assert math.isclose(a, .01387312356273937 if later else .011699877790578905 if segment else .01007596192292711, rel_tol=1.e-11)
for key,value in (("omega_b",ob),("omega_m",om),("h0",h)):
    assert math.isclose(number(cfg[key]),value,rel_tol=1.e-6)
# Use the constants from patch/cuRamses/{cooling_module,units}.f90.
rhoc,mh,kb,x = 1.88e-29,1.66e-24,1.38062e-16,.76
assert math.isclose(dens, om*rhoc*(h/100)**2/a**3, rel_tol=1.e-7)
nh = dens*x/mh
t2 = (number(cfg["gamma"])-1)*mh/kb*(length/time)**2
bounds = [data[k][:2] for k in ("minimum","maximum")]
assert all(0 < lo <= hi and math.isfinite(hi) for lo,hi in zip(*bounds))
print(json.dumps(dict(model=branch, epoch=a, leaves=data["leaves"],
                      nH_cm3=[row[0]*nh for row in bounds],
                      T_over_mu_K=[row[1]*t2 for row in bounds],
                      scope="Global leaf extrema at the saved endpoint." if segment else "Global leaf extrema before the restart interval."),
                 indent=2, allow_nan=False))
