"""Reconcile the four retired test outputs with the previous RAR audit on Grammar."""
from pathlib import Path
import json
import subprocess
import sys

if not __debug__:
    raise SystemExit("Use Python without -O")
here = Path(__file__).resolve().parent
results = here.parent
sys.path.insert(0, str(results / "rar_storage_audit_20270102"))
import reconcile

prior = results / "g451_qdirect_cleanup_1924549"
audit = results / "g451_capture_audit_1924416"
fixed = results / "g451_capture_grid_1924450/measured"
for folder in [prior, audit, fixed, results / "g451_capture_rows_1924429"]:
    subprocess.run(["sha256sum", "--strict", "--quiet", "-c", "bundle.sha256"],
                   cwd=folder, check=True)
subprocess.run([sys.executable, "-IsB", fixed / "verify.py"], stdout=sys.stderr, check=True)
current = json.loads(subprocess.check_output([sys.executable, "-IsB", prior / "verify.py"]))
old = json.loads((prior / "verification.json").read_text())
assert current["receipts"] == old["receipts"] and old["ledgers"] == 41
assert (here / "before.json").read_bytes() == (here / "after.json").read_bytes()
assert current["g451"] == json.loads((here / "after.json").read_text())
manifest = {Path(k): v for v, k in (line.split() for line in (audit / "parents.sha256").read_text().splitlines())}
plan = json.loads((here / "plan.json").read_text())
removed = reconcile.rows(here / "removed.tsv")
assert len(plan) == len(removed) == 4
parent = reconcile.base / "runs/g451_q_capture_Uo6Z3rPA"
for row, item in zip(removed, plan, strict=True):
    f = reconcile.base / item["path"]
    assert parent in f.parents and f.suffix == ".h5"
    assert row["path"] == item["path"] and row["sha256"] == item["sha256"] == manifest[f]
    assert [int(row[key]) for key in ("bytes", "allocated_bytes")] == item["stat"][2:4]
assert (parent / "seeded/run/output_00001/data_00001.h5").samefile(
    reconcile.base / "runs/g451_q_transition_Zlm22Usm/l13/b/cut/output_00001/data_00001.h5")
reconcile.later.extend(row["receipt"][:-4] for row in old["receipts"][34:])
reconcile.later.append(here.name + "/removed")
report = reconcile.audit()
assert report["receipts"][:-1] == old["receipts"]
assert report["net_bytes"] == old["net_bytes"] + 183025664
assert report["paths"] == old["paths"] + 4 and report["g451"] == current["g451"]
for k in ("z39_pair_bytes", "z29_qumond_bytes", "shared_restart_links", "shared_restart_sha256"):
    report[k] = current[k]
print(json.dumps(report, indent=2))
