"""Separate the initial gas-field and gravity changes at z=99."""
import json
import math
from pathlib import Path
import re

base = Path("/gpfs/kjhan/RAR_QUMOND/runs")
cases = {}
for key, name, marker in [
    ("original", "peak_dual_l14_1776485", "DUAL_MASK_STEP_VERIFIED"),
    ("cross", "peak_cross_gas_step_1779192", "CROSS_GAS_STEP_VERIFIED"),
    ("newton", "peak_cross_gas_newton_1779229", "CROSS_GAS_STEP_VERIFIED"),
]:
    root = base / name
    assert (root / "COMPLETE").read_text().strip() == marker
    log = (root / "rank_0.log").read_text()
    model = "F" if key == "newton" else "T"
    assert re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+0\b", log) == [model]*3
    pubs = [[float(x) for x in s.split()[:10]] for s in log.split("RAR_QUMOND_PUBLICATION_V1")[1:]]
    assert len(pubs) == 3 and all(len(row)==10 and all(map(math.isfinite,row)) for row in pubs)
    assert pubs[0][3] > 0 and (pubs[0][4] > 0) == (model == "T")
    info = json.loads((root / "summary.json").read_text())
    assert [p[-1] for p in pubs] == info["rms_force"]
    inputs = dict(line.split(maxsplit=1)[::-1] for line in (root/"inputs.sha256").read_text().splitlines())
    fields = {k:v for k,v in inputs.items() if re.fullmatch(r"ic\d+/ic_.*",k)}
    assert len(fields)==70
    nml = (root/"effective.nml").read_text()
    if key == "original":
        reference, original, binary = nml, fields, inputs["ramses_final3d"]
        times = [p[1] for p in pubs]
        assert times[0]<times[1]==times[2]
    elif key == "cross":
        assert nml == reference and fields.keys()==original.keys()
        changed = {k for k in fields if fields[k]!=original[k]}
        assert changed == {f"ic{i}/ic_{f}" for i in range(8,15) for f in ("deltab","velbx","velby","velbz")}
        exchanged = fields
    else:
        assert nml == reference.replace(" use_mond=.true.", " use_mond=.false.")
        assert fields == exchanged
    assert inputs["ramses_final3d"] == binary and [p[1] for p in pubs] == times
    assert all(p[2]==47607589 and p[-1]>0 for p in pubs)
    cases[key] = dict(run=name,initial=pubs[0][-1],final=pubs[-1][-1],gas_mass=info["gas_mass"],energy=info["energy"])
q, n = cases["cross"], cases["newton"]
assert math.isclose(q["gas_mass"], n["gas_mass"], rel_tol=1e-9)
print(json.dumps(dict(binary=binary,times=times,cases=cases,
    initial_volume_rms_Q_over_N=q["initial"]/n["initial"],
    initial_volume_rms_Q_exchanged_over_original=q["initial"]/cases["original"]["initial"],
    final_energy_fraction_Q_minus_N=(q["energy"]-n["energy"])/n["energy"]),indent=2,allow_nan=False))
