#!/bin/bash
#SBATCH --job-name=rar-g451-clean1923418
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_clean1923418_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_clean1923418_%j.err
set -euo pipefail
umask 077
module purge
module load gnu14
audit=/gpfs/kjhan/RAR_QUMOND/analysis/g451_original_capacity_1923418
src=/gpfs/kjhan/RAR_QUMOND/runs/g451_original_capacity_YA3Wt3iQ
cd "$audit"
cmp "$0" "$audit/cleanup.sbatch"
test "$(cat submitted)" = 1923442
test "$(cat checked/jobid)" = 1923442
test "$(cat checked/COMPLETE)" = EVALUATED
sha256sum --strict --status -c checked/evidence.sha256
sha256sum --strict --status -c saved.sha256
cd "$src"
sha256sum --strict --status -c inputs.sha256 logs.sha256 snapshots.sha256 parents.sha256
cmp snapshots.sha256 "$audit/snapshots.sha256"
cd "$audit"
test ! -e removed.tsv
/home/kjhan/miniconda3/bin/python -IsB - remove <<'PY'
from pathlib import Path
import os, hashlib, csv, stat, json, sys
base=Path('/gpfs/kjhan/RAR_QUMOND')
d=Path('/gpfs/kjhan/RAR_QUMOND/runs/g451_original_capacity_YA3Wt3iQ')
a=Path('/gpfs/kjhan/RAR_QUMOND/analysis/g451_original_capacity_1923418')
assert d.resolve(strict=True)==d and d.owner()=='kjhan' and (d/'submitted.txt').read_text().strip()=='1923418'
assert (d/'revision.txt').read_text().strip()=='a380f62c9f0c3a56c3be4e717e57d99147873045'
assert (d/'l/cut/output_00001').resolve(strict=True)==base/'runs/peak_l_p3r_AddKbgNh/continuous/output_00001'
paths=[]
for m,k in [('l',2),('q',1)]:
    for arm in ['cut','control','expanded']:
        n=k+int(arm!='cut')
        target=d/m/arm/f"output_{n:05d}"
        assert (target/'COMPLETE').read_text().strip()==f"{n:05d}"
        paths.append(target/f"data_{n:05d}.h5")
        if arm!='cut':
            assert (d/m/arm/f"output_{k:05d}").resolve(strict=True)==d/m/'cut'/f"output_{k:05d}"
assert (a/'snapshots.sha256').read_bytes()==(d/'snapshots.sha256').read_bytes()
manifest={d/p:h for h,p in (line.split() for line in (a/'snapshots.sha256').read_text().splitlines())}
assert list(manifest)==paths and len(paths)==6
checked=[]
for p in paths:
    s=p.lstat()
    assert p.resolve(strict=True)==p and stat.S_ISREG(s.st_mode) and s.st_nlink==1 and s.st_uid==os.getuid()
    assert s.st_size < 100*1024**2 and s.st_size>0 and hashlib.sha256(p.read_bytes()).hexdigest()==manifest[p]
    checked.append((p,s))
total=sum(s.st_blocks*512 for p,s in checked)
print(total,total/2**20,(700797036544+total)/2**30)
if sys.argv[1]=='remove':
    assert (a/'checked/jobid').read_text().strip()=='1923442'
    assert (a/'checked/COMPLETE').read_text().strip()=='EVALUATED'
    assert set(json.loads((a/'checked/report.json').read_text()))=={'l','q'}
    with (a/'removed.tsv').open('x') as log:
        out=csv.writer(log,delimiter='\t',lineterminator='\n')
        out.writerow(['path','bytes','allocated_bytes','sha256'])
        for p,s in checked:
            now=p.lstat()
            assert p.resolve(strict=True)==p and (now.st_ino,now.st_size,now.st_ctime_ns,now.st_nlink)==(s.st_ino,s.st_size,s.st_ctime_ns,1)
            p.unlink()
            out.writerow([p.relative_to(base),s.st_size,s.st_blocks*512,manifest[p]])
            log.flush()
            assert not os.path.lexists(p)
    assert (d/'l/cut/output_00001/data_00001.h5').is_file()

PY
sha256sum removed.tsv snapshots.sha256 checked/report.json >cleanup.sha256
echo "$SLURM_JOB_ID" >CLEANED
