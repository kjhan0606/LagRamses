"""Check the archived grid test and extend the 34-ledger storage audit on Grammar."""
from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "rar_storage_audit_20270102"))
import reconcile

if not __debug__:
    raise SystemExit("Run without -O")
reconcile.later = [*reconcile.later, here.name + "/removed"]
report = reconcile.audit()
assert (report["ledgers"], report["paths"], report["net_bytes"]) == (35, 1014, 700841666560)
assert report["g451"]["missing"] == []
result = json.loads((here / "comparison.json").read_text())
assert result["counters"]["match"] and max(result["max_scaled_error"].values()) < 1e-7
row, = reconcile.rows(here / "removed.tsv")
assert row["sha256"] + "  b/resume/output_00002/data_00002.h5" in (here / "snapshot.sha256").read_text().splitlines()
print(json.dumps(report, indent=2))
