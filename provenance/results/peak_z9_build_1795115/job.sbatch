#!/bin/bash
#SBATCH --job-name=rar-z9-wide-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_build.sbatch)
src=$base/builds/peak_qfixed_1780430
(cd "$src"
 grep -Fxq Q_FIXED_BUILD_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 echo '6bd2bd4e9892c11113832b6bad5866d5bc1280acce17b5610de7dae8f424b6b9  build.log
be70392a0b205ce7c3c9cded9d6714f137276b188c0e13761bbcbd9e4f25e513  instrumented.f90
6843dd325433b2327ac50e8077db3a0f32819ebb16e0b509328a01d926860af2  ramses_final3d' |sha256sum --strict --status -c -)
d=$base/builds/peak_z9_build_${SLURM_JOB_ID:?}
mkdir "$d";cd "$d";trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "Isolated diagnostic build only. No snapshots or backups. 2 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_z9_build.py >build.py
mkdir -p patch/lagRamses
cp "$src"/patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/lagRamses/
cp "$src"/{kernel.o,caller.o,wrapper.o,instrumented.o} .
module purge && module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$src/compiler.txt"
/home/kjhan/miniconda3/bin/python -IsB build.py "$src" >build.log 2>&1
grep -aFq WIDE_TOTAL ramses_final3d
grep -aFq WIDE_WORK ramses_final3d
diff -u --label before.f90 --label after.f90 "$src/instrumented.f90" instrumented.f90 >wide.patch || test "$?" -eq 1
sha256sum instrumented.f90 ramses_final3d *.o "$src/artifacts.sha256" >products.sha256
sha256sum revision.txt compiler.txt build.py job.sbatch policy.txt products.sha256 wide.patch >artifacts.sha256
echo Z9_BINARY128_SUMS_BUILT >COMPLETE
