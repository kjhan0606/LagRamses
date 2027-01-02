"""Check the two one-step particle inventories and all earlier receipts on Grammar."""
import hashlib
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run without -O")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "rar_storage_audit_20270102"))
import reconcile

previous = here.parent / "g451_capture_retired_1921491"
old = json.loads((previous / "verification.json").read_text())
before = json.loads((here / "before.json").read_text())
assert before == json.loads((here / "after.json").read_text())
assert all(value == old[key] for key, value in before.items())
plan = json.loads((here / "plan.json").read_text())
for key, sha in plan["evidence"].items():
    path = reconcile.base / key
    assert path.stat().st_size < 8000000 and hashlib.sha256(path.read_bytes()).hexdigest() == sha
rows = reconcile.rows(here / "removed.tsv")
for name, item, row in zip(["zoom_mass_1269469", "g205_l11_inv_1273720"], plan["files"], rows, strict=True):
    assert item["path"] == row["path"] == f"runs/{name}/output_00001/data_00001.h5"
    assert item["sha256"] == row["sha256"]
    assert [int(row["bytes"]), int(row["allocated_bytes"])] == item["stat"][1:3]
    run = reconcile.base / "runs" / name
    manifest = run / ("artifacts.sha256" if name.startswith("zoom") else "output_files.sha256")
    assert row["sha256"] + "  output_00001/data_00001.h5" in manifest.read_text().splitlines()
assert old["ledgers"] == 42
reconcile.later.extend(row["receipt"][:-4] for row in old["receipts"][34:])
reconcile.later.append(here.name + "/removed")
report = reconcile.audit()
assert report["receipts"][:-1] == old["receipts"]
assert report["net_bytes"] == old["net_bytes"] + 4898455552
assert report["hdf5"] == old["hdf5"] + 2 and report["g451"] == before["g451"]
for run, size in before["z39_pair_bytes"].items():
    assert (reconcile.base / "runs" / run / "output_00005/data_00005.h5").stat().st_size == size
q29 = reconcile.base / "runs/g451_z29_q_1913546/output_00006/data_00006.h5"
assert q29.stat().st_size == before["z29_qumond_bytes"]
report.update(z39_pair_bytes=before["z39_pair_bytes"], z29_qumond_bytes=q29.stat().st_size)
print(json.dumps(report, indent=2))
