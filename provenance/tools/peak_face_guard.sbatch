#!/bin/bash
#SBATCH --job-name=rar-peak-face-guard
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_face_guard_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_face_guard_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
parent=$base/builds/peak_z9_kick_1795150
old_rev=26dbffe2848686cdc0557f095e95118d4e11593f
show() { git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_face_guard.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(cd "$parent"; grep -Fxq Z9_BINARY128_KICK_BUILT COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256 source.sha256)

test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
out=$base/builds/peak_face_guard_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s\n' 'One isolated parent relink and two-rank failure regression. Products are executables and compact logs.' >output_policy.txt
for file in peak_face_kernel.f90 peak_face_mpi.py peak_face_failure_test.f90; do show "$file" > "$file"; done
git -C "$repo" show "$old_rev:provenance/tools/peak_face_kernel.f90" > old_kernel.f90
/home/kjhan/miniconda3/bin/python -IsB peak_face_mpi.py peak_face_kernel.f90 kernel.f90
sha256sum "$parent"/{artifacts.sha256,products.sha256,source.sha256,build.log} >parent.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
mpiifx --version >compiler.txt
cmp compiler.txt "$parent/compiler.txt"
mpiifx -O2 -fp-model strict -c old_kernel.f90 -o old_kernel.o
mpiifx -O2 -fp-model strict -fpp -DPEAK_TEST_MPI -c peak_face_failure_test.f90 -o test.o
mpiifx test.o old_kernel.o -o old_face_test
mpiifx -O2 -fp-model strict -c kernel.f90 -o kernel.o
mpiifx test.o kernel.o -o guarded_face_test

/home/kjhan/miniconda3/bin/python -IsB - "$parent" >relink.log <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

parent = Path(sys.argv[1])
commands = (shlex.split(line) for line in (parent / "build.log").read_text().splitlines())
link = [cmd for cmd in commands if "kernel.o" in cmd and "sync.o" in cmd and "ramses_final3d" in cmd][-1]
link = [str(parent / arg) if arg.endswith(".o") and not Path(arg).is_absolute() else arg for arg in link]
kernel, = [i for i, arg in enumerate(link) if Path(arg).name == "kernel.o"]
subprocess.run(link, check=True)
subprocess.run(["cmp", "ramses_final3d", str(parent / "ramses_final3d")], check=True)
link[kernel] = "kernel.o"
subprocess.run(link, check=True)
PY

srun --mpi=pmi2 ./old_face_test >old_face.log
srun --mpi=pmi2 ./guarded_face_test >guarded_face.log
cmp old_face.log guarded_face.log
if timeout 35s srun --mpi=pmi2 --kill-on-bad-exit=0 ./guarded_face_test reject >reject.log 2>&1; then
    echo 'Expected the limiter to reject the low-order state' >&2
    exit 1
else
    status=$?
    test "$status" -ne 124
fi
grep -Fq PEAK_FACE_LOW_ORDER reject.log
grep -Fq PEAK_FACE_LOW_LEFT reject.log
grep -iq MPI_Abort reject.log
sha256sum --strict --status -c parent.sha256
sha256sum job.sbatch revision.txt output_policy.txt *.f90 peak_face_mpi.py parent.sha256 \
    compiler.txt relink.log ramses_final3d old_face.log guarded_face.log reject.log >artifacts.sha256
echo PEAK_FACE_MPI_GUARD_VERIFIED >COMPLETE
