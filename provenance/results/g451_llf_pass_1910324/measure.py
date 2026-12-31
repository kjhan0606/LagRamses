import hashlib
import json
import math
from pathlib import Path
import re
import sys

root = Path(sys.argv[1])
terminal = int(sys.argv[2])
raw = (root/"rank_0.log").read_bytes()
number = rb"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?"
wall = re.compile(rb"(?m)^[ \t]*Total running time:[ \t]*("+number+rb")[ \t]+s[ \t]*$")
native = re.compile(rb"(?m)^[ \t]*RAR_GLOBAL_INVENTORY_V1after_native_birth[ \t]+(\d+)[ \t]+("+number+rb")[ \t]*$")
steps = list(native.finditer(raw))
match, = [m for m in steps if int(m[1])+1 == terminal]
last = wall.search(raw, match.end())
assert last and not native.search(raw, match.end(), last.start())
prefix = raw[:last.end()]
def floating(value):
    return float(value.replace(b'D', b'E').replace(b'd', b'e'))
def scan(marker, count):
    pattern = re.compile(rb"(?m)^[ \t]*"+marker+rb"((?:\s+"+number+rb"){"+str(count).encode()+rb"})(?=\s|$)")
    return [[floating(v) for v in m[1].split()] for m in pattern.finditer(prefix)]
clocks = [floating(t) for t in wall.findall(prefix)]
gas = scan(b"RAR_GLOBAL_INVENTORY_V1after_native_birth",34)
field = scan(b"RAR_QUMOND_PUBLICATION_V1",10)
assert len(gas)==len(clocks)
assert [int(r[0]) for r in gas]==list(range(621,terminal))
assert all(r[2]==19 and r[3]>0 and r[22]>0 and int(r[25])>=0 and int(r[-1])>=0 for r in gas)
assert all(a<b for a,b in zip(clocks,clocks[1:]))
pinned = (root/"revision.txt").read_text().strip()
assert pinned == "b65e44a491afbf151fc5950c2ac87833937e20ec"
deck = (root/"effective.nml").read_bytes()
assert re.search(rb"(?m)^\s*riemann='llf'$",deck)
assert re.search(rb"(?m)^\s*slope_type=9$",deck)
assert re.search(rb"(?m)^\s*pressure_fix=\.false\.$",deck)
latest = [r for r in field if r[0]>=terminal-4]
assert {int(r[0]) for r in latest}==set(range(terminal-4,terminal))
max_residual = max(abs(value) for r in latest for value in r[5:7])
assert math.isfinite(max_residual)
assert b"nonpositive raw evolving gas internal energy" not in prefix
values = []
for r, t in zip(gas[-6:],clocks[-6:],strict=True):
    values.append(dict(completed_step=int(r[0])+1, aexp=r[1], redshift=1/r[1]-1,
                       elapsed_seconds=t, gas_mass_box=r[3], leaves=int(r[22]),
                       stars=int(r[25]), sinks=int(r[-1])))
print(json.dumps(dict(job=1910324, revision=pinned, previous_failure_state=648,
    checked_step=terminal, source_log=str(root/"rank_0.log"),
    prefix_bytes=len(prefix), prefix_sha256=hashlib.sha256(prefix).hexdigest(),
    deck_sha256=hashlib.sha256(deck).hexdigest(), measurements=values,
    maximum_recent_relative_poisson_residual=max_residual,
    average_seconds_last_eight=(clocks[-1]-clocks[-9])/8,
    max_relative_gas_mass_change=max(abs(r[3]/gas[0][3]-1) for r in gas)), indent=2, allow_nan=False))
