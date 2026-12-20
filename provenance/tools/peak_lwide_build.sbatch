#!/bin/bash
#SBATCH --job-name=rar-lwide-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lwide_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lwide_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_lwide_build.sbatch)
old=$base/builds/peak_limited_1780300
src=$base/builds/peak_eint_stage_1779989
(cd "$old";grep -Fxq LIMITED_BUILD_VERIFIED COMPLETE
 echo '7cd0bad6314e190dcc8bcda732d2bcbc33da276e343c31206d6c1d6520bc4c9f  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256)
(cd "$src";grep -Fxq EINT_WORK_BUILD_VERIFIED COMPLETE
 echo '14e612e220decf65775886f0680d7a1e9819126d9fe672fd0a0c47331c50195b  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256)
cmp "$old/ramses_final3d" "$base/runs/peak_parent_z9_1795166/ramses_final3d"
out=$base/builds/peak_lwide_build_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo 'Independent LCDM inventory accumulation. Build only. No simulation or output dumps. Budget 2 GiB.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_lwide_build.py >build.py
mkdir -p patch/lagRamses
cp "$src"/patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/lagRamses/
cp "$old"/{kernel.o,caller.o,wrapper.o} .
module purge && module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$src/compiler.txt"
unset PYTHONOPTIMIZE
/home/kjhan/miniconda3/bin/python -IsB build.py "$old" "$src" >build.log 2>&1
grep -aFq WIDE_TOTAL ramses_final3d
grep -aFq WIDE_WORK ramses_final3d
diff -u --label before.f90 --label after.f90 "$src/instrumented.f90" instrumented.f90 >wide.patch || test "$?" -eq 1
sha256sum instrumented.f90 ramses_final3d *.o "$old/artifacts.sha256" "$src/artifacts.sha256" >products.sha256
sha256sum revision.txt compiler.txt build.py job.sbatch policy.txt products.sha256 wide.patch >artifacts.sha256
echo LCDM_WIDE_SUMS_BUILT >COMPLETE
