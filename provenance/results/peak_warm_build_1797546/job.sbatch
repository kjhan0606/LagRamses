#!/bin/bash
#SBATCH --job-name=rar-warm-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_warm_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_warm_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_warm_build.sbatch)
root=$base/builds/peak_warm_build_$SLURM_JOB_ID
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
d=$base/builds/peak_dual_birth_1776581
(cd "$d"
 grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE
 grep -Fxq 458ee76b677dd8be276a1ee22f3b94fcb86e84bd revision.txt
 echo '0cf8f7f415047f31201f27b6354d1773edded875a71042bb698419021fe24352  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
mpiifx --version >compiler.txt
cmp compiler.txt "$d/compiler.txt"
for f in amr_index.h qumond_composite_runtime.f90;do show "patch/lagRamses/$f" >"$f";done
cmp amr_index.h "$d/source/patch/lagRamses/amr_index.h"
cmp "$d/source/patch/lagRamses/qumond_composite_runtime.f90" <(git -C "$repo" show 458ee76b:patch/lagRamses/qumond_composite_runtime.f90)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$d/source/patch/lagRamses/amr_step.jaehyun.f90"
mv qumond_composite_runtime.f90 candidate.f90
cp "$d/source/patch/lagRamses/qumond_composite_runtime.f90" .
# Only transplant the four changes in 59f6b7e1. The declaration goes
# beside saved_gas because the old solver has no earlier_delta.
src=patch/lagRamses/qumond_composite_runtime.f90
change=59f6b7e1743bedb9288110440a1665d8b68f960a
cmp candidate.f90 <(git -C "$repo" show "$change:$src")
git -C "$repo" diff -U1 "$change^" "$change" -- "$src" >solver.diff
test "$(grep -c '^@@' solver.diff)" = 4
test "$(grep -Fc 'real(dp),allocatable :: saved_gas(:)' qumond_composite_runtime.f90)" = 1
decl=$(grep -F '+  real(dp),allocatable :: regrid_guess(:,:)' solver.diff |cut -c2-)
sed -i "/real(dp),allocatable :: saved_gas(:)/a\\$decl" qumond_composite_runtime.f90
awk '/^@@/{n++} n>1' solver.diff | patch --batch --forward -F0 --no-backup-if-mismatch qumond_composite_runtime.f90
grep -Fxq "$decl" qumond_composite_runtime.f90
sha256sum job.sbatch revision.txt compiler.txt policy.txt solver.diff candidate.f90 amr_index.h qumond_composite_runtime.f90 "$d"/{artifacts,objects}.sha256 >inputs.sha256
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
if grep -aFq RAR_QUMOND_REGRID_SHADOW_V1 ramses_final3d;then exit 1;fi
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1
export RAR_QUMOND_COMPOSITE_EVOLVE=0 RAR_QUMOND_STELLAR_SOURCES=0 RAR_QUMOND_SINK_SOURCES=0
export RAR_QUMOND_COMPOSITE_EXPORT=0 RAR_QUMOND_COMPOSITE_CONTINUUM=0
for k in 0 1;do
    for resolution in 5 4;do
        RAR_QUMOND_FFT_PRECOND=$k ./test_qumond_fixed_epoch "$resolution" >>epoch$k.log 2>&1
    done
    test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch$k.log)" = 2
    test "$(grep -c '^PASS three-level frozen publication' epoch$k.log)" = 2
done
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt compiler.txt commands.txt epoch*.log ramses_final3d test_qumond_fixed_epoch >artifacts.sha256
echo WARM_BUILD_VERIFIED >COMPLETE
