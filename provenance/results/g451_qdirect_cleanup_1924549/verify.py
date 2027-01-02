"""Read the named RAR cleanup ledgers and check the live G451 inputs on Grammar."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run without -O")
results = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(results / "rar_storage_audit_20270102"))
import reconcile

base = reconcile.base
prior = results / "g451_capture_cleanup_1924450"
last = results / "g451_qdirect_capture_1924549"
seed = base / "runs/g451_q_transition_Zlm22Usm/l13/b/cut/output_00001/data_00001.h5"
assert seed.resolve(strict=True) == seed
with seed.open("rb") as fp:
    digest = hashlib.file_digest(fp, "sha256").hexdigest()
assert digest == "409b149e7157bdf02777f480768947c809f2d67755d9a732df254b2a948632ce"
for folder in [prior] + [results / f"g451_qdirect_capture_{j}" for j in (1924511, 1924531, 1924549)]:
    subprocess.run(["sha256sum", "--strict", "--quiet", "-c", "bundle.sha256"], cwd=folder, check=True)
    if folder == prior:
        continue
    run = Path((folder / "arguments.txt").read_text().splitlines()[-1])
    assert run.parent == base / "runs" and run.name.startswith("g451_qdirect_capture_")
    for arm in ("original", "guarded", "promoted", "forced"):
        link = run / arm / "output_00001"
        assert link.is_symlink() and link.resolve(strict=True) == seed.parent
        assert (link / seed.name).samefile(seed)
subprocess.run([sys.executable, "-IsB", last / "verify.py"], stdout=sys.stderr, check=True)
old = json.loads((prior / "verification.json").read_text())
assert old["ledgers"] == 40
reconcile.later.extend(Path(row["receipt"]).with_suffix("").as_posix() for row in old["receipts"][34:])
reconcile.later.append(last.name + "/removed")
report = reconcile.audit()
assert report["receipts"][:-1] == old["receipts"]
assert report["paths"] == old["paths"] + 12 and report["hdf5"] == old["hdf5"] + 12
assert report["net_bytes"] == old["net_bytes"] + 552173568
assert report["g451"]["missing"] == [] and report["g451"]["protected_paths"] == 832
for run, size in old["z39_pair_bytes"].items():
    assert (base / "runs" / run / "output_00005/data_00005.h5").stat().st_size == size
report["z39_pair_bytes"] = old["z39_pair_bytes"]
q29 = base / "runs/g451_z29_q_1913546"
manifest = (q29 / "checkpoint.sha256").read_bytes()
assert manifest == (results / "g451_z29_q_1913546/checkpoint.sha256").read_bytes()
assert hashlib.sha256(manifest).hexdigest() == "35876fd3e0a19aa336f0398683b6b2ff7c51de3f762369cc6dec79716859f958"
data = q29 / "output_00006/data_00006.h5"
assert data.resolve(strict=True) == data and data.stat().st_size == 10989900008
for line in manifest.decode().splitlines():
    sha, name = line.split()
    if q29 / name != data:
        assert hashlib.sha256((q29 / name).read_bytes()).hexdigest() == sha
report.update(z29_qumond_bytes=data.stat().st_size, shared_restart_links=12, shared_restart_sha256=digest)
print(json.dumps(report, indent=2))
