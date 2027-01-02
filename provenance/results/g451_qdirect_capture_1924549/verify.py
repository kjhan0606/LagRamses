"""Verify all three comparisons from their archived reports, including both failures."""
import json
import hashlib
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Use Python without -O")
here = Path(__file__).resolve().parent
folders = [here.parent / f"g451_qdirect_capture_{j}" for j in (1924511, 1924531, 1924549)]
def read(folder, name):
    return json.loads((folder / name).read_text())

def check(folder, table, path, original):
    sha = hashlib.sha256((folder / path).read_bytes()).hexdigest()
    assert sha + "  " + original in (folder / table).read_text().splitlines()

for folder in folders:
    check(folder, "spool.sha256", "job.sbatch", "job.sbatch")
    assert (folder/"control.nml").read_bytes() == (here/"control.nml").read_bytes()
    for arm in ("original", "guarded", "promoted", "forced"):
        check(folder, "stage.sha256", "forced.nml" if arm=="forced" else "control.nml", arm+"/effective.nml")
    assert not read(folder, "guarded-comparison.json")["changed_datasets"]
    raw = read(folder, "promoted-comparison.json")
    assert (raw["attributes"], raw["datasets"]) == (82, 250)
    assert set(raw["changed_attributes"]) == {"header/ngrid_current", "header/qumond_source_mode"}
    assert (folder / "FAILED").exists() == (folder != here)
    assert len((folder/"snapshots.sha256").read_text().splitlines()) == 4
first, second, last = [read(d, "promoted-comparison.json")["changed_datasets"] for d in folders]
assert first["particles/identity"]["unequal"] == 827
assert set(second) == {"particles/v_3", "sinks/vsink_3", "sinks/jsink_1", "sinks/jsink_2", "sinks/jsink_3"}
assert max(v["scaled"] for v in second.values()) < 1.4e-15
assert not last
for name in ("job.sbatch", "stage.sha256", "result.json", "validation.txt", "build.log"):
    check(here, "artifacts.sha256", name, name)
for arm in ("original", "guarded", "promoted", "forced"):
    check(here, "artifacts.sha256", "runtime-"+arm+".txt", arm+"/runtime.txt")
status = read(here, "status.json")
assert any(j["id"]=="1924549" and j["state"]=="COMPLETED" and j["exit_code"]=="0:0" for j in status["jobs"])
v = read(here, "result.json")
o = v["original"]
assert o["census"]["hdf5"] == dict(total=4283, dm=0, sinks=2, stars=65, clouds=4218)
assert len(o["births"]) == 32 and o["history"]["max_drift"] < 2.e-11
assert o["history"]["energy"] > 0 and o["history"]["max_residual"] <= 1.e-9
for arm, mode in (("guarded",127), ("promoted",255)):
    a = v[arm]
    assert a["mode"]==mode and a["mesh"]["ngrid_current"]==a["mesh"]["owned_per_rank"][0]==44
    assert a["comparison"] == read(here, arm+"-comparison.json")
    for key in ("history", "births", "census", "aexp"):
        assert a[key] == o[key]
assert v["promoted"]["groups"] == [[s,2,2] for s in range(4,8)]
assert v["forced"]["groups"] == [[4,2,1]]
e = v["forced"]["event"]
assert (e["step"],e["survivor"],e["final_sinks"],e["stars"]) == (4,1,1,41)
print("Verified the two failures, all 250 unchanged datasets in both controls and the separate capture.")


with (here / "removed.tsv").open() as stream:
    removed = list(csv.DictReader(stream, delimiter="\t"))
expected = {}
for folder in folders:
    root = Path((folder / "arguments.txt").read_text().splitlines()[-1]).relative_to("/gpfs/kjhan/RAR_QUMOND")
    for row in (folder / "snapshots.sha256").read_text().splitlines():
        digest, filename = row.split()
        expected[str(root/filename)] = digest
assert len(expected) == len(removed) == 12
assert {row["path"]: row["sha256"] for row in removed} == expected
assert sum(int(row["allocated_bytes"]) for row in removed) == 552173568
