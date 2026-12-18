"""Compare only the first pre-evolution volume RMS on the same L8-L14 mesh."""
from pathlib import Path
import json
import math
import re

base = Path("/gpfs/kjhan/RAR_QUMOND/runs")
parents = {
    "q": ("peak_dual_series_1776625", "DUAL_SERIES_VERIFIED"),
    "n": ("peak_dual_newton_1777551", "DUAL_NEWTON_VERIFIED"),
    "anchor": ("peak_dual_l14_1776485", "DUAL_MASK_STEP_VERIFIED"),
    "qx": ("peak_cross_gas_step_1779192", "CROSS_GAS_STEP_VERIFIED"),
    "nx": ("peak_cross_gas_newton_1779229", "CROSS_GAS_STEP_VERIFIED"),
}
runs, decks, fields = {}, {}, {}
for key,(name,marker) in parents.items():
    root=base/name
    assert (root/"COMPLETE").read_text().strip()==marker
    inputs={p:h for h,p in (r.split(maxsplit=1) for r in (root/"inputs.sha256").read_text().splitlines())}
    fields[key]={p:h for p,h in inputs.items() if re.fullmatch(r"ic\d+/ic_.*",p)}
    assert len(fields[key])==70
    decks[key]=(root/"effective.nml").read_text()
    log=(root/"rank_0.log").read_text()
    mond=key not in ("n","nx")
    assert re.search(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+0\b",log)[1]==("T" if mond else "F")
    row=list(map(float,log.split("RAR_QUMOND_PUBLICATION_V1",1)[1].split()[:10]))
    assert all(map(math.isfinite,row)) and row[0]==0 and row[2]==47607589 and row[9]>0
    assert row[3]>0 and (row[4]>0)==mond and max(map(abs,row[5:7]))<1e-9
    runs[key]=dict(name=name,binary=inputs["ramses_final3d"],time=row[1],rms=row[9],residuals=row[5:7])
assert len({r["time"] for r in runs.values()})==1
for a,b in (("q","n"),("qx","nx")):
    assert fields[a]==fields[b] and runs[a]["binary"]==runs[b]["binary"]
    assert decks[a].replace(" use_mond=.true."," use_mond=.false.")==decks[b]!=decks[a]
assert fields["q"]==fields["anchor"]
assert decks["anchor"]==decks["qx"] and runs["anchor"]["binary"]==runs["qx"]["binary"]
assert decks["q"]==decks["anchor"].replace(" nstepmax=1\n"," nstepmax=9\n").replace(
    " foutput=1000000000\n"," foutput=8\n").replace(" slope_type=2\n"," slope_type=1\n")
assert fields["q"].keys()==fields["qx"].keys()
assert {p for p,h in fields["q"].items() if fields["qx"][p]!=h}=={
    f"ic{i}/ic_{f}" for i in range(8,15) for f in ("deltab","velbx","velby","velbz")}
def ratio(a,b):
    return runs[a]["rms"]/runs[b]["rms"]
assert abs(ratio("q","anchor")-1)<1e-9
print(json.dumps(dict(runs=runs,original=ratio("q","n"),exchanged=ratio("qx","nx"),
    q_change=ratio("qx","anchor"),n_change=ratio("nx","n"),
    ratio_change=ratio("qx","nx")/ratio("q","n"),anchor_offset=ratio("q","anchor")-1),
    indent=2,allow_nan=False))
