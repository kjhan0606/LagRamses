"""Reproduce the convergence rates and check pinned sources rather than the current tree."""
import hashlib
import json
from pathlib import Path
import subprocess

assert __debug__
rev=Path("revision.txt").read_text().strip()
for line in Path("source.sha256").read_text().splitlines():
    digest,file=line.split()
    assert file.startswith("../../../")
    src=subprocess.check_output(["git","show",rev+":"+file[9:]])
    assert hashlib.sha256(src).hexdigest()==digest
p=Path("grammar")
assert (p/"revisions.txt").read_text().splitlines()==[rev,"8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e"]
assert (p/"COMPLETE").read_text().strip()=="BIMOND_MATTER_VARIABLES_CHECKED"
x=json.loads((p/"comparison.json").read_text())
d=Path("../bimond_g451_dust_grid_1923738")
y=json.loads((d/"comparison.json").read_text())
assert (p/"base.sha256").read_bytes()==(d/"base.sha256").read_bytes()
assert x["relative_log10_gain"]==y["log10_relative_growth"]
assert x["start"]==y["aexp"][0] and x["end"]==y["aexp"][2]
assert x["modes"]==y["modes"]==1054 and x["shells"]==y["shells"]==54
assert x["indistinguishable_unit_transfer_in_binary64"]["both"]==1054
previous=None
for n,r in zip((32768,65536,131072),x["results"],strict=True):
    assert n==r["steps"]
    v=sum(r["relative_rms"],[])+r["maximum_relative_error_in_difference"]
    assert len(v)==8 and all(0<e<1.e-3 for e in v)
    if previous:
        rates=[a/b for a,b in zip(previous,v)]
        assert 15 < min(rates) <= max(rates) < 17
        print(n,"ratio range",min(rates),max(rates))
    print(n,max(v))
    previous=v
assert max(previous)<1.e-6
