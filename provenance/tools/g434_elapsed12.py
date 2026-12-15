"""Compare Group 434 thermal intervals with the exact flat matter + Lambda age."""
import json
import math
from pathlib import Path
import re
import struct

header = struct.unpack("<4i9fi", Path("header.bin").read_bytes())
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
children = []
for (lev,end,secs,endpoint),(k,a,t) in zip(clock,calls,strict=True):
    i = int(lev)
    a = float(a)
    if i==13:
        # Each active pair spans the current L12 interval, even after an inactive gap.
        if not children:
            last[13]=last[12]
        children.append(a)
    elif children:
        if i!=12 or len(children)!=2 or children[-1]!=a:
            raise ValueError("Broken adaptive pair")
        children.clear()
    if k!=lev or end!=t or not last[i]<a<1 or not 0<float(secs)<float(endpoint):
        raise ValueError("Invalid clock pairing")
    exact = age(a)-age(last[i])
    rows.append(dict(level=i,start=last[i],end=a,seconds=float(secs),exact=exact,
                     relative=float(secs)/exact-1,endpoint_relative=float(endpoint)/exact-1))
    last[i]=a
audit=json.loads(Path("adaptive.json").read_text())
base=range(8,13)
sub=[x for x in rows if x["level"]==13]
if (children or not sub or len(sub)!=audit["level13_calls"]
        or len({last[i] for i in base})!=1
        or [sum(x["level"]==i for x in rows) for i in base]!=[12,12,24,48,96]):
    raise ValueError("Unexpected adaptive history")
prior=json.loads(Path("elapsed.json").read_text())["intervals"]
if len(prior)!=48 or prior!=rows[:48]:
    raise ValueError("Archived thermal clock prefix changed")
elapsed = (age(last[8])-age(a0))/(365.25*86400e6)
fine = audit["proper_Myr"]
report = dict(final_z=1/last[8]-1,analytic_Myr=elapsed,solver_Myr=fine,
              relative_total=fine/elapsed-1,max_abs_relative=max(abs(x["relative"]) for x in rows),
              coarse_endpoint_relative=[x["endpoint_relative"] for x in rows if x["level"]==8],
              level13_calls=len(sub),max_relative13=max(abs(x["relative"]) for x in sub),
              worst_by_level={i:max(abs(x["relative"]) for x in rows if x["level"]==i) for i in range(8,14)},
              intervals=rows)
print(json.dumps(report,indent=2,allow_nan=False))
