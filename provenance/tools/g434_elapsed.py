"""Compare Group 434 thermal intervals with the exact flat matter + Lambda age."""
import json
import math
from pathlib import Path
import re
import struct

header = struct.unpack("<4i8fi", Path("header.bin").read_bytes())
a0, om, ol, h0, ob = header[-6:-1]
if header[:4] != (48,256,256,256) or header[-1]!=48 or om+ol!=1 or not 0<ob<om<1:
    raise ValueError("Unexpected extended flat GRAFIC header")
deck = Path("effective.nml").read_text()
for field, expected in zip(("omega_m","omega_l","h0","omega_b"),(om,ol,h0,ob)):
    value, = re.findall(r"^\s*"+field+r"=([^\s]+)",deck,re.M)
    if float(value)!=expected:
        raise ValueError(field)

# Use the same Mpc conversion as the solver to isolate integration errors.
def age(a):
    return (3.08e24/(1e5*h0))*2*math.asinh(math.sqrt(ol/om)*a**1.5)/(3*math.sqrt(ol))

log = Path("run.log").read_text()
clock = re.findall(r"\[RAR_FRW_CLOCK\] level=(\d+) end=\s*(\S+) dt=\s*\S+ seconds=\s*(\S+) endpoint_seconds=\s*(\S+)",log)
calls = re.findall(r"\[RAR_COOLING_LEVEL\] level=(\d+) step=\d+ aexp=\s*(\S+) time_code=\s*(\S+)",log)
last = {i:a0 for i in range(8,13)}
rows = []
for (lev,end,secs,endpoint),(k,a,t) in zip(clock,calls,strict=True):
    i = int(lev)
    a = float(a)
    if k!=lev or end!=t or not last[i]<a<1 or not 0<float(secs)<float(endpoint):
        raise ValueError("Invalid clock pairing")
    exact = age(a)-age(last[i])
    rows.append(dict(level=i,start=last[i],end=a,seconds=float(secs),exact=exact,
                     relative=float(secs)/exact-1,endpoint_relative=float(endpoint)/exact-1))
    last[i]=a
if len(set(last.values()))!=1 or [sum(x["level"]==i for x in rows) for i in last]!=[3,3,6,12,24]:
    raise ValueError("Unexpected refinement history")
elapsed = (age(last[8])-age(a0))/(365.25*86400e6)
fine = json.loads(Path("audit.json").read_text())["proper_Myr"]
report = dict(final_z=1/last[8]-1,analytic_Myr=elapsed,solver_Myr=fine,
              relative_total=fine/elapsed-1,max_abs_relative=max(abs(x["relative"]) for x in rows),
              coarse_endpoint_relative=[x["endpoint_relative"] for x in rows if x["level"]==8],
              intervals=rows)
print(json.dumps(report,indent=2,allow_nan=False))
