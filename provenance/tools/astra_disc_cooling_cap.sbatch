#!/bin/bash
#SBATCH --job-name=rar-disc-cool-cap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_cap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_cap_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_disc_cooling_cap.sbatch")
build=$base/builds/peak_dual_birth_1781639
prior=$base/runs/astra_disc_cooling_1782063
root=$base/runs/astra_disc_cooling_cap_$SLURM_JOB_ID
mkdir "$root";cd "$root"
echo "$rev" >revision.txt
cp "$0" job.sbatch
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "Single frozen state only from 1782063, no IC evolution or snapshots or backups. Budget 1 GiB with 2 GiB free." > policy.txt
(cd "$prior"
 echo '01bb910ba922899a4e0ced8b288a93bc1213b6c8a0a6b257a1028cc9fb2887d1  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build"
 sha256sum --strict --status -c objects.sha256
 cmp source/patch/cuRamses/cooling_module.f90 <(git -C "$repo" show "$(cat revision.txt):patch/cuRamses/cooling_module.f90"))
mkdir on
cp "$prior"/on/cell.bin on/
cp "$prior"/{commands.txt,summary.json,replay.f90} .
cp "$build"/source/patch/cuRamses/cooling_module.f90 original.f90
ln -s "$build"/source/bin/*.o .
cp "$build"/source/bin/*.mod .
for f in cap.o replay.o;do test ! -e "$f";done
sha256sum on/cell.bin original.f90 commands.txt summary.json replay.f90 cooling_module.o policy.txt job.sbatch revision.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1
for key in ${!RAR_@};do unset "$key";done
for f in context.o capture.o replay.o;do test ! -e "$f";done
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - <<'PY' > build.log 2>&1
from pathlib import Path
import json,shlex,subprocess
s=Path('original.f90').read_text()
one='if (iter > 500) then'
two='  ! End loop over active cells'
assert s.count(one)==s.count(two)==1
Path('cap.f90').write_text(s.replace(one,'if (iter > 65536) then').replace(two,"  write(*,'(A,I0)')'COUNT ',iter\n"+two))
commands=[shlex.split(x) for x in Path('commands.txt').read_text().splitlines()]
for c in (commands[0],commands[2],commands[-1]):
    a=[{'capture.f90':'cap.f90','capture.o':'cap.o','cooling_module.o':'cap.o','replay':'cap'}.get(x,x) for x in c]
    print(shlex.join(a),flush=True)
    subprocess.run(a,check=True)
old=json.loads(Path('summary.json').read_text())
data=[]
for n in (1,2,4,8,16,256,8192,16384,32768,65536,131072):
    out=subprocess.check_output(['./cap',str(n),'256'],text=True).splitlines()
    key,count,dt,chunk,t2=out.pop().split()
    assert key=='FINISHED' and int(count)==len(out)==n and float(dt)==old['captured']['dt_seconds']==float(chunk)*n
    it=[int(line.split()[1]) for line in out if line.startswith('COUNT ')]
    assert len(it)==n and min(it)>0 and 0<float(t2)<1e6
    if 16<=n<=16384:
        assert float(t2)==old['by_varmax']['256'][n.bit_length()-1]['T2']
    data.append(dict(n=n,T2=float(t2),total=sum(it),peak=max(it)))
for x in data:
    x['relative_to_finest']=x['T2']/data[-1]['T2']-1
Path('cap.json').write_text(json.dumps(data,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 1073741824
sha256sum inputs.sha256 cap.f90 build.log cap cap.json > artifacts.sha256
echo FROZEN_CELL_EXTENDED_CAP_VERIFIED > COMPLETE
