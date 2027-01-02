"""Check the G451 shared input and reconcile the named removal records on Grammar."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run without -O")
here = Path(__file__).resolve().parent
results = here.parent
sys.path.insert(0, str(results / "rar_storage_audit_20270102"))
import reconcile

base = reconcile.base
old = json.loads((results / "g451_capacity_cleanup_1923872/verification.json").read_text())
assert old["ledgers"] == 37
reconcile.later.extend(["g451_q_grid_restart_1920177/removed",
                        "g451_capacity_cleanup_1923872/first/removed",
                        "g451_capacity_cleanup_1923872/removed"])
clock = results / "g451_well_clock_1919072/measured"
grid = results / "g451_capture_grid_1924450/measured"
for folder in (clock, grid):
    subprocess.run(["sha256sum", "--strict", "--quiet", "-c", "bundle.sha256"],
                   cwd=folder, check=True)
prefix = "runs/g451_well_clock_OxeIkgU4/"
assert (base / prefix / "claimed/jobid").read_text().strip() == "1919072"
assert (base / prefix / "removed.tsv").read_bytes() == (clock / "removed.tsv").read_bytes()
streams = reconcile.rows(clock / "removed.tsv")
normalized = reconcile.rows(here / "streams.tsv")
assert len(streams) == len(normalized) == 34
for row, item in zip(streams, normalized):
    assert item == dict(path=prefix + row["file"], allocated=row["allocated"],
                        bytes=row["bytes"], sha256=row["sha256"])
assert len(reconcile.rows(grid / "removed.tsv")) == 4
links = reconcile.rows(here / "replaced.tsv")
assert len(links) == 2
shared = "runs/g451_q_transition_Zlm22Usm/l13/b/cut/output_00001/data_00001.h5"
assert {row["shared_file"] for row in links} == {shared}
assert {row["old_path"] for row in links} == {
    "runs/g451_q_capture_" + name + "/seeded/input/data_00001.h5"
    for name in ("Uo6Z3rPA", "KFSyJM0x")}
source = base / shared
assert source.resolve(strict=True) == source
with source.open("rb") as stream:
    digest = hashlib.file_digest(stream, "sha256").hexdigest()
assert digest == "409b149e7157bdf02777f480768947c809f2d67755d9a732df254b2a948632ce"
for row in links:
    path = base / row["old_path"]
    assert row["sha256"] == digest and path.samefile(source)
    assert (path.parents[1] / "run/output_00001/data_00001.h5").samefile(source)
    assert digest + "  seeded/input/data_00001.h5" in (path.parents[2] / "parents.sha256").read_text().splitlines()
reconcile.later.extend(["g451_capture_grid_1924450/measured/removed",
                        here.name + "/streams", here.name + "/replaced"])
report = reconcile.audit()
assert report["receipts"][:37] == old["receipts"]
assert report["ledgers"] == 40 and report["paths"] == old["paths"] + 40
assert report["net_bytes"] == old["net_bytes"] + 189267968 + 3450896384 + 89159680
assert report["g451"]["missing"] == [] and report["g451"]["protected_paths"] == 832
for run, size in old["z39_pair_bytes"].items():
    assert (base / "runs" / run / "output_00005/data_00005.h5").stat().st_size == size
report["z39_pair_bytes"] = old["z39_pair_bytes"]
print(json.dumps(report, indent=2))
