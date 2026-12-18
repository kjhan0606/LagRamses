"""Diagnostic only. Compare live lists to the gathered inventory after redistribution."""
import json
import math
from pathlib import Path
import re
import sys

from g434_sink_tree_summary import read_files, MODULI
from lcdm_peak_l13_gate import buffered_grids

grids = buffered_grids()
total = 8**8 + 7*sum(n for l,n in grids.items() if l>8)
tree = json.loads(Path("tree_summary.json").read_text())
assert tree["passed"] and len(tree["records"]) == 4
before, = [s for s in tree["records"] if s["sequence"] == 2 and s["stage"] == "before"]
records = read_files(Path("base"),8)
assert set(records) == {(1,"base")}
slots = records[1,"base"]
assert set(slots)==set(range(1,9))
for slot in slots.values():
    capacity, free, listed, seen, *errors = slot["list"]
    assert capacity == free + listed and free == seen and not any(errors)
    assert slot["summary"][2:5] == [listed,0,0]
    assert all(map(math.isfinite,slot["inventory"]))
count = sum(s["list"][2] for s in slots.values())
mass = math.fsum(s["inventory"][0] for s in slots.values())
fingerprint = [sum(s["summary"][i] for s in slots.values())%m for i,m in enumerate(MODULI)]
remote = sum(s["summary"][6] for s in slots.values())
rows = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+",Path("run.log").read_text())
assert rows[1::2][-2:] == ["before_agn","after_agn"] and len(rows[1::2])==8
a,b = [list(map(float,row.split()[:33])) for row in rows[2::2][-2:]]
assert a==b and a[0]==1 and a[2]==18 and not any(a[24:29]+a[31:])
mode = sys.argv[1]
report = dict(mode=mode,grids=grids,expected=total,base_count=count,base_mass=mass,remote=remote,
              fingerprint=fingerprint,reported_count=a[22],reported_mass=a[23],repeated=a[29],invalid=a[30],
              missing_from_report=count-a[22],same_as_gathered=fingerprint==before["fingerprint"])
print(json.dumps(report,indent=2,allow_nan=False),flush=True)
assert count == total == before["count"] and math.isclose(mass,before["mass"],rel_tol=1.e-8)
assert report["same_as_gathered"]

markers = re.findall(r"RAR_MERGED_AGN_INVENTORY_V1\s+(\w+)\s+(\d+)", Path("run.log").read_text())
if mode == "merged":
    assert markers == [("before_agn","1"),("after_agn","1")]
    assert a[22] == count and a[29] == a[30] == 0 and math.isclose(a[23],mass,rel_tol=1.e-12)
else:
    assert mode == "original" and not markers
    # Negative control only. The stale-list diagnostic must reproduce its known failure.
    assert count-a[22] == 8747 and a[29:31] == [155635921.,4425.]
