"""Reconcile the named RAR cleanup ledgers on Grammar without scanning run trees."""
import csv
import json
import os
import subprocess
import sys
import tempfile
from datetime import datetime
from hashlib import sha256
from pathlib import Path

base = Path("/gpfs/kjhan/RAR_QUMOND")
results = Path(__file__).resolve().parents[1]
original = results / "rar_storage_audit_20270101"
later = """g451_compact_duplicates_1802602/replaced
rar_timestep_cleanup_20270101_1914/removed
rar_failed_trials_20270101/removed
rar_phase_archive_20270101/replaced
rar_peak_fdm_cleanup_20270101/phase/replaced
rar_peak_fdm_cleanup_20270101/fdm/removed
rar_tracer_cleanup_20270102/removed
rar_tracer_cleanup_20270102/replaced
rar_peak_fields_20270102/replaced
rar_zoom_noise_20270102/replaced
rar_zoom_masks_20270102/replaced
rar_test_copies_20270102/replaced
rar_test_copies_20270102/removed
rar_pilot_fields_20270102/replaced
rar_nepoch_cleanup_20270102/removed
rar_g205_cleanup_20270102/removed
rar_dmo_tests_20270102/removed""".splitlines()


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def audit():
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        def replay(name, *args):
            stdout = subprocess.check_output(
                [sys.executable, "-IsB", original/name, *args], text=True)
            return json.loads(stdout)
        previous = replay("verify.py", folder)
        assert (folder/"ledgers.tsv").read_bytes() == (original/"ledgers.tsv").read_bytes()
        inputs = replay("g451_inputs.py", "--paths", folder/"paths")
        protected = set(map(Path, (folder/"paths").read_text().splitlines()))
    names = [row["receipt"] for row in rows(original/"ledgers.tsv")]
    names.extend(name+".tsv" for name in later)
    seen, targets = set(), set()
    ledgers = []
    for name in names:
        path = results/name
        entries = [json.loads(path.read_text())] if path.suffix == ".json" else rows(path)
        count = dict(files=0, hdf5=0, links_removed=0, copies_linked=0, net_bytes=0)
        for item in entries:
            dest = base/next(item[k] for k in ("path", "relative_path", "absolute_path",
                       "path_relative_to_rar_root", "compact_path", "old_path") if k in item)
            assert dest.is_relative_to(base) and ".." not in dest.parts
            assert dest not in seen and dest not in protected, dest
            seen.add(dest)
            if path.name == "replaced.tsv":
                target = base/(item.get("original_path") or item["shared_file"])
                assert target.is_relative_to(base) and ".." not in target.parts
                assert dest.is_symlink() and dest.resolve(strict=True) == target, dest
                assert target.is_file() and target.stat().st_size > 0, target
                targets.add(target)
                old = int(item.get("old_allocated") or item["original_bytes_allocated"])
                link = int(item.get("link_allocated") or item["link_bytes_allocated"])
                assert old-link == int(item.get("net_bytes", old-link)) > 0
                count["net_bytes"] += old-link
                count["copies_linked"] += 1
            else:
                assert not os.path.lexists(dest), dest
                if item.get("kind") in ("link", "symlink"):
                    count["links_removed"] += 1
                else:
                    count["files"] += 1
                    count["hdf5"] += int(dest.suffix == ".h5")
                    count["net_bytes"] += int(item.get("allocated_bytes") or item["allocated"])
        ledgers.append(dict(receipt=name, sha256=sha256(path.read_bytes()).hexdigest(), **count))
    assert not targets.intersection(seen)
    total = {k: sum(row[k] for row in ledgers) for k in count}
    assert sum(total[k] for k in ("files","links_removed","copies_linked")) == len(seen)
    return dict(checked=datetime.now().astimezone().isoformat(), ledgers=len(ledgers),
                paths=len(seen), shared_originals=len(targets), **total,
                net_GiB=round(total["net_bytes"]/2**30, 3),
                checkpoint_bytes=previous["checkpoint_sizes"],
                ic_files=previous["initial_condition_files"], g451=inputs, receipts=ledgers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    print(json.dumps(audit(), indent=2))
