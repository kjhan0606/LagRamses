"""Reproduce the z=29 G451 QUMOND summary using small archived records."""
import csv
import hashlib
import json
import math
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled")
here = Path(__file__).resolve().parent


def read(name):
    return json.loads((here / name).read_text())


def archived(root, *names):
    manifest = (root / "artifacts.sha256").read_text().splitlines()
    for name in names:
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() + "  " + name in manifest


archived(here, "summary.json", "checkpoint.sha256", "population.json", "overlap.json",
         "policy.json", "logs.sha256", "inputs.sha256", "revision.txt")
archived(here / "clock", "summary.json", "revision.txt", "inputs.sha256", "writers.txt")
before, after = read("z39.json"), read("summary.json")
clock, plan = read("clock/summary.json"), read("projection.json")
live = plan["z29"]["q"]
assert (here / "COMPLETE").read_text().strip() == "G451_Z29_VERIFIED q"
assert (here / "clock/COMPLETE").read_text().strip() == "G451_FEEDBACK_REPLAY_VERIFIED"
assert live["checkpoint"]["writer_sha256"] + "  output_00006/data_00006.h5" in (
    here / "checkpoint.sha256").read_text().splitlines()
for field in live["checkpoint"]:
    if field != "writer_sha256":
        assert after[field] == live["checkpoint"][field]
with (here / "accounting.psv").open() as f:
    bills = {r["JobIDRaw"]: r for r in csv.DictReader(f, delimiter="|")}
for job in ("1913546", "1923278"):
    assert bills[job]["State"] == "COMPLETED" and bills[job]["ExitCode"] == "0:0"
assert (before["step"], after["step"]) == (779, 959)
assert clock["status"] == "no_stars" and clock["stellar_mass"]["new_stars"] == 0
for state, z in ((before, 39), (after, 29)):
    assert state["model"] == "q" and math.isclose(state["aexp"], 1 / (1+z), rel_tol=1e-12)
    assert all(state[k] == 0 for k in ("active_stars", "sinks", "cumulative_births", "particles"))
assert clock["feedback"]["relative_clock_difference"] < 1.e-6
assert plan["z24"]["q"]["basis"] == "saved_z29"
key = "peak_tagged_hydrogen_cm3"
ratio = after[key] / before[key]
print(json.dumps(dict(updates=after["step"]-before["step"], seconds=int(bills["1913546"]["ElapsedRaw"]),
                      peak_ratio=ratio, comoving_peak_ratio=ratio*(after["aexp"]/before["aexp"])**3,
                      elapsed_myr=clock["feedback"]["proper_interval_myr"],
                      forecast_hours=plan["z24"]["q"]["estimated_hours"]), indent=2))
