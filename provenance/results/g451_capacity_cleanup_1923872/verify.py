"""Verify two G451 test cleanups and reconcile all 37 named RAR ledgers on Grammar."""
import json
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'rar_storage_audit_20270102'))
import reconcile

if not __debug__:
    raise SystemExit("Run without -O")
first = here / 'first'
second = here.parent / 'g451_capacity_result_1923872'
for folder, manifests in [(first, ['cleanup.sha256', 'checked/evidence.sha256']),
                          (second, ['bundle.sha256', 'artifacts.sha256'])]:
    subprocess.run(['sha256sum', '--strict', '--quiet', '-c', *manifests],
                   cwd=folder, check=True)
assert (first / 'CLEANED').read_text().strip() == '1923456'
assert (first / 'checked/jobid').read_text().strip() == '1923442'
assert (first / 'snapshots.sha256').read_bytes() == (
    here.parent / 'g451_original_capacity_1923418/snapshots.sha256').read_bytes()
results = json.loads((second / 'report.json').read_text())
assert set(results) == {'l', 'q'} and all(v['full_equality'] for v in results.values())
for folder, ledger, run, manifests, n in [
        (first, first, 'g451_original_capacity_YA3Wt3iQ', ['snapshots'], 6),
        (second, here, 'g451_capacity_cont_cQUdewZB', ['seeds', 'snapshots'], 8)]:
    expected = {}
    for name in manifests:
        for line in (folder / (name + '.sha256')).read_text().splitlines():
            digest, relative = line.split()
            expected[f'runs/{run}/{relative}'] = digest
    rows = reconcile.rows(ledger / 'removed.tsv')
    assert len(rows) == len(expected) == n
    assert {row['path']: row['sha256'] for row in rows} == expected
reconcile.later.extend(['g451_q_grid_restart_1920177/removed',
                        here.name + '/first/removed', here.name + '/removed'])
report = reconcile.audit()
assert (report['ledgers'], report['paths'], report['net_bytes']) == (37, 1028, 701476448256)
assert report['g451']['missing'] == []
for run, size in [("g451_z39_l_1913267", 16985244536), ("g451_z39_q_1910324", 10883748248)]:
    checkpoint = reconcile.base / "runs" / run / "output_00005/data_00005.h5"
    assert checkpoint.is_file() and checkpoint.stat().st_size == size
    report.setdefault("z39_pair_bytes", {})[run] = size
print(json.dumps(report, indent=2))
