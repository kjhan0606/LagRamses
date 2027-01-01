"""Check measured speed ratios and errors in three archived G451 solver comparisons."""
import csv
import json
import math
from pathlib import Path

assert __debug__
jobs = {r["JobIDRaw"]:r for r in csv.DictReader(Path("slurm.psv").open(), delimiter="|")}
for job in ("1917645", "1917702", "1921601"):
    assert (jobs[job]["State"], jobs[job]["ExitCode"]) == ("COMPLETED","0:0")


def read(name):
    return json.loads(Path(name).read_text())


def check_speed(before,after,reported):
    assert before > 0 and after > 0 and math.isclose(before/after, reported, rel_tol=1.e-12)
    print(f"{before:.3f} -> {after:.3f} s, speed ratio {before/after:.5f}, time saved {100*(1-after/before):.3f}%")


early = read("g451_fft_zoom_1917645/comparison.json")
arms = early["arms"]
for name in ("baseline_before","baseline_after"):
    for measure in ("second_update_seconds", "launcher_seconds"):
        print(name,measure,end=" ")
        check_speed(arms[name][measure],arms["reused"][measure],early["speedup_by_control"][measure][name])
assert all(a['max_residual'] <= 1.e-9 and a["iterations"] == 89 for a in arms.values())
assert early["accuracy_against_first_baseline"]["reused"]["max_force_difference_over_rms"] < 1.e-7

zoom = read("g451_z39_fft_replay_rbsAIQC6/comparison.json")
assert zoom["ranks"] == 64 and zoom["completed_steps"] == [779,780,781]
assert zoom["new_snapshots"] == zoom["new_backups"] == 0
arms = zoom["arms"]
for arm in arms.values():
    assert arm["rank_placement"] == arms["reference_first"]["rank_placement"]
    assert arm["linear_iterations"] == 263 and arm["publications"] == 10
    assert arm["max_relative_residual"] <= 1.e-9
    assert arm["warm_step_seconds"] == sum(arm["step_seconds"][1:])/2
for i, order in enumerate(("first","second")):
    trial = "shared_"+order
    check_speed(arms["reference_"+order]["warm_step_seconds"],arms[trial]["warm_step_seconds"],
                zoom["warm_step_speedup_per_order"][i])
    for key,count in (("volume",163840),("zoom",28266)):
        err = zoom["force_agreement_against_first_reference"][trial][key]
        assert err["samples"] == count and 0 <= err["max_force_difference_over_rms"] <= 1.e-7
        assert 0 <= err["relative_rms_density"] <= 1.e-7
        print(order,key,count,err["max_force_difference_over_rms"],err["relative_rms_density"])

root = Path("g451_live_remap_6DqvyS9f")
live = read(root/"comparison.json")
assert not live["review_required"] and len(live["epochs"]) == 20
assert live["reference"]["ledger_counts"] == live["remap"]["ledger_counts"]
for name in ("reference","remap"):
    arm = live[name]
    assert arm["births"] == 65 and arm["seeds"] == 2
    assert arm["largest_relative_residual"] <= 1.e-9
    print(name,"total iterations",sum(arm["iterations"]))
peak = max(e["force"][1] for e in live["epochs"])
assert peak == live["max_cell_force_over_rms"] < 1.e-7
names = {row.split("  ")[1] for row in (root/"exports.sha256").read_text().splitlines()}
assert len(names) == 408
print("Peak relative cell acceleration difference", peak)
print("Temporary file hashes",len(names))
