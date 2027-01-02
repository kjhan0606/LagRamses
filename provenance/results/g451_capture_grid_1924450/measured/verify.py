"""Check the compact 1924450 evidence without reading retired dumps."""
import hashlib
import json
from pathlib import Path

d = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run without -O")
assert (d/'COMPLETE').read_text().strip() == 'G451_QUMOND_CAPTURE_ALIGNED_RESTART_VERIFIED'
job, = [j for j in json.loads((d/'scheduler.json').read_text())['jobs'] if j['id']=='1924450']
assert job['state']=='COMPLETED' and job['exit_code']=='0:0'
files = (d/'artifacts.sha256').read_text().splitlines()
for name in ('result.json', 'runtime.txt', 'validation.txt', 'compiler.txt', 'runtime-seeded.txt', 'build.txt'):
    original = {'runtime-seeded.txt':'seeded/run/runtime.txt', 'build.txt':'build.log'}.get(name, name)
    # Restore the extra blank line printed by mpiifx --version for the raw digest.
    payload = (d/name).read_bytes() + (b'\n' if name == 'compiler.txt' else b'')
    assert hashlib.sha256(payload).hexdigest()+'  '+original in files
assert (d/'snapshots.sha256').read_text().splitlines()==[s for s in files if s.endswith('.h5')]
v = json.loads((d/'result.json').read_text())
r = v['restarted']
for g, step in [(v['cut_grid'], 2), (r['grid'], 4), (v['seeded_grid'], 5)]:
    assert g['step']==step
    assert [sum(col) for col in zip(*g['levels'].values(), strict=True)] == g['owned_per_rank']
    assert g['ngrid_current']==g['owned_per_rank'][0]
assert r['attributes']==81 and r['datasets']==215
assert r['grid']['owned_per_rank']==[29,34,37,34]
assert set(r['aligned'])=={'stars','cloud'}
diffs = []
for family, count in [('stars',4), ('cloud',2109)]:
    data = r['aligned'][family]
    assert data['count']==count and len(data['fields'])==15
    diffs.extend(f.get('scaled',f['unequal']) for f in data['fields'].values())
for key, change in r['differences_in_storage_order'].items():
    if key.startswith('particles/'):
        assert key.split('/')[1] in r['aligned']['stars']['fields']
    else:
        assert key.split('/')[0] in ('gravity','hydro','sinks')
        diffs.append(change['scaled'])
assert max(diffs)==r['max_scaled_difference'] and all(0<=x<=1.e-6 for x in diffs)
assert all(event['survivor']==2 and event['step']==0 for event in v['capture'].values())
seed=v['seeded_promotion']
assert (seed['step'],seed['survivor'],seed['stars'],seed['final_sinks'])==(4,1,41,1)
print('Verified counts and maximum scaled difference',r['grid']['owned_per_rank'],max(diffs))

import csv
with (d/'removed.tsv').open() as stream:
    removed = list(csv.DictReader(stream, delimiter='\t'))
assert len(removed)==4 and sum(int(row['allocated_bytes']) for row in removed)==189267968
prefix = "runs/g451_q_capture_KFSyJM0x/"
for row in removed:
    assert row['path'].startswith(prefix)
    assert row['sha256']+'  '+row['path'][len(prefix):] in files
