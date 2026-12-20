#!/bin/bash
#SBATCH --job-name=rar-regrid-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_regrid_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_regrid_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_regrid_build.sbatch)
root=$base/builds/peak_regrid_build_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
echo "Private CPU relink and fixed-epoch tests. No ICs, snapshots or backups. 4 GiB budget, $free bytes free." >policy.txt
d=$base/builds/peak_morton_1793431
(cd "$d"
 grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 grep -Fxq 3cfd1e72e0a5907ffe0b6806a4246bc701f9009c revision.txt
 echo '0c5d1ab8e5e80699c76b57a70e9d9bcbfe38c0d02aaf6088c64f70ed2960acb8  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
mpiifx --version >compiler.txt
cmp compiler.txt "$d/compiler.txt"
for f in amr_index.h qumond_composite_runtime.f90;do show "patch/lagRamses/$f" >"$f";done
cmp amr_index.h "$d/source/patch/lagRamses/amr_index.h"
cmp "$d/source/patch/lagRamses/qumond_composite_runtime.f90" <(git -C "$repo" show 3cfd1e72:patch/lagRamses/qumond_composite_runtime.f90)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$d/source/patch/lagRamses/amr_step.jaehyun.f90"
sha256sum job.sbatch revision.txt compiler.txt policy.txt amr_index.h qumond_composite_runtime.f90 "$d"/{artifacts,objects}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - "$d" >commands.txt <<'PY'
from pathlib import Path
import sys,shlex,subprocess
d=Path(sys.argv[1])
b=d/'source/bin'
def command(log,target):
    line,=[t for t in (d/log).read_text().splitlines() if t.startswith("mpiifx ") and (" -o "+target+" ") in t+" "]
    return shlex.split(line)
def run(args):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
obj="qumond_composite_runtime.o"
compile=command("make.log",obj)
run(["-I." if v=="-I../patch/lagRamses" else "qumond_composite_runtime.f90" if v.endswith("/qumond_composite_runtime.f90") else v for v in compile]+["-I"+str(b)])
for log,target in (("make.log","ramses_final3d"),("epoch0.log","test_qumond_fixed_epoch")):
    args=command(log,target)
    assert args.count(obj)==1
    run([str(b/v) if v.endswith(".o") and v!=obj else v for v in args])
PY
grep -aFq RAR_QUMOND_REGRID_GUESS_V1 ramses_final3d
for k in 0 1;do
    RAR_QUMOND_FFT_PRECOND=$k ./test_qumond_fixed_epoch >epoch$k.log 2>&1
    grep -q 'PASS fixed-epoch QUMOND interface regression' epoch$k.log
done
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt compiler.txt commands.txt epoch*.log ramses_final3d test_qumond_fixed_epoch >artifacts.sha256
echo REGRID_BUILD_VERIFIED >COMPLETE
