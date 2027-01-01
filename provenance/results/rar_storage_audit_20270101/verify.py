"""Read only the individual, named RAR deletion receipts and protected paths."""
import csv, json, os, stat, sys
from pathlib import Path
from datetime import datetime
from collections import Counter
from hashlib import sha256

results=Path(__file__).resolve().parents[1]
root=Path('/gpfs/kjhan/RAR_QUMOND')
target=Path(sys.argv[1])
assert __debug__ and json.loads((root/'project_identity.json').read_text())['source_root']==str(results.parents[3])
assert target.is_dir() and not (target/'verification.json').exists()
names="""g451_raw_cleanup_1913050
g451_q4_repack_cleanup_1896632
rar_completed_test_cleanup_20270101
g434_raw_cleanup_20270101
rar_rejected_snapshots_20270101_1804895_1269303
rar_benchmark_raw_cleanup_20270101
rar_retired_hydro_raw_20270101_073512
rar_retired_validation_raw_20270101_084105
rar_retired_static_raw_20270101_095046
rar_rejected_z9_ddo154_raw_20270101
g451_l32_repack_cleanup_1899194
rar_rejected_lcdm_z71_raw_1793735
rar_retired_qpp_g480_raw_20270101_142357
rar_raw_cleanup_20270101_test_data/caches
rar_raw_cleanup_20270101_test_data/bimond
g451_uniform_duplicates_20270101
rar_storage_audit_20270101""".splitlines()
seen=set()
kept=set()
rows=[]
def verify(f):
    assert f.is_relative_to(root) and '..' not in f.parts
    s=f.lstat()
    assert stat.S_ISREG(s.st_mode) and s.st_size>0 and s.st_uid==os.getuid(),f
    kept.add(f)
for name in names:
    d=results/name
    if name=='g451_q4_repack_cleanup_1896632':
        receipt=d/'receipt.json'
        entries=[json.loads(receipt.read_text())]
    else:
        receipt=d/'removed.tsv'
        with receipt.open() as fin:
            entries=list(csv.DictReader(fin,delimiter='\t'))
    count=Counter()
    for e in entries:
        f=root/next(e[k] for k in ['path','relative_path','absolute_path','path_relative_to_rar_root'] if k in e)
        assert f.is_relative_to(root) and '..' not in f.parts and f not in seen, f
        try: f.lstat()
        except FileNotFoundError: pass
        else: raise ValueError('reappeared '+str(f))
        seen.add(f)
        if e.get('kind','file') in ('link','symlink'):
            count['links']+=1
        else:
            count['regular']+=1
            count['allocated']+=int(e.get('allocated_bytes') or e['allocated'])
            if f.suffix=='.h5':
                count['snapshots']+=1
            replacement=e.get('replacement') or e.get('duplicate_of_or_link_target')
            if replacement:
                verify(root/replacement)
    rows.append(dict(receipt=str(receipt.relative_to(results)),sha256=sha256(receipt.read_bytes()).hexdigest(),
                     files=count['regular'],hdf5=count['snapshots'],links=count['links'],allocated_bytes=count['allocated']))
def checksums(f):
    return [line.split(maxsplit=1) for line in f.read_text().splitlines() if line.strip()]
replacements=len(kept)
checkpoints={}
for name in ('g451_step621_l_1804836','g451_step621_q_1804835','g451_z39_q_1910324','g451_extend_l_1804770','g451_extend_q_1804769'):
    d=root/'runs'/name
    verify(d/'COMPLETE')
    paths=[d/path for h,path in checksums(d/'checkpoint.sha256') if path.endswith('.h5')]
    assert len(paths)==1
    verify(paths[0])
    checkpoints[str(paths[0].relative_to(root))]=paths[0].stat().st_size
seeds={}
for name in ('g451_l13_ic_pair_1912083','g451_seed_pair_1801685'):
    d=root/'initial_conditions'/name
    verify(d/'COMPLETE')
    n=0
    for spec,folder in [('fields.sha256',d),('noise.sha256',d/'l')]:
        for h,path in checksums(d/spec):
            verify(folder/path)
            n+=1
    seeds[name]=n
assert not seen.intersection(kept)
with (target/'ledgers.tsv').open('x') as out:
    w=csv.DictWriter(out,list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
data={k:sum(row[k] for row in rows) for k in ['files','hdf5','links','allocated_bytes']}
data.update(dict(checked_kst=datetime.now().astimezone().isoformat(),ledgers=len(rows),paths_absent=len(seen),
                 distinct_replacement_files=replacements,checkpoint_sizes=checkpoints,initial_condition_files=seeds,
                 allocated_GiB=round(data['allocated_bytes']/(1<<30),4)))
(target/'verification.json').write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps(data,indent=2))
