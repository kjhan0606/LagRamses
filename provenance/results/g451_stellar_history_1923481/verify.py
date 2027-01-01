"""Verify the recorded timeline comparison independently of its equality flags."""
import json
from pathlib import Path
import csv
import math

folder = Path(__file__).resolve().parent
with (folder/"accounting.psv").open() as stream:
    jobs = {r["JobIDRaw"]: r for r in csv.DictReader(stream, delimiter="|")}
assert jobs["1923459"]["State"].startswith("CANCELLED") and jobs["1923459"]["Elapsed"] == "00:00:00"
assert jobs["1923481"]["State"] == "COMPLETED" and jobs["1923481"]["ExitCode"] == "0:0"
assert (folder/"COMPLETE").read_text().strip() == "G451_STELLAR_HISTORY_CONTROLS_MEASURED"
data = json.loads((folder/"controls.json").read_text())
for name in ("lcdm", "qumond_l12", "qumond_l13"):
    records = data[name]
    ref = records["through"]
    assert records["restart"] == ref and records["same_membership"]
    if name == "qumond_l13":
        assert records["fallback"] == ref
    a, b = ref["first"], ref["last"]
    assert a["aexp"] < b["aexp"] and b["stars"] - a["stars"] == ref["new_stars"]
    if name == "lcdm":
        assert (a["stars"], b["stars"]) == (75, 126)
        assert a["groups"] == b["groups"] == 0 and ref["status"] == "missing_frame"
    else:
        assert (a["stars"], b["stars"]) == (33, 65)
        assert a["groups"] == b["groups"] == 8 and ref["status"] == "reciprocal"
        assert ref["shared_stars"] == ref["new_in_selection"] == 4
        assert ref["shared_birth_mass_fraction_first"] == 1.
        assert math.isclose(ref["new_birth_mass_fraction"] + ref["shared_birth_mass_fraction_last"], 1.)
        assert round(100*ref["new_birth_mass_fraction"], 2) == 45.59
    print(name, a["stars"], b["stars"], ref["status"])
