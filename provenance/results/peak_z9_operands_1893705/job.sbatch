#!/bin/bash
#SBATCH --partition=normal
#SBATCH --job-name=rar-z9-operands
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_operands_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_operands_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_operands.sbatch)
src=$base/builds/peak_z9_kick_1795150
(cd "$src"
 grep -Fxq Z9_BINARY128_KICK_BUILT COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_kick_1795150/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 products.sha256 source.sha256
 echo '2c5cbc7e97088c3a52edb467c107398def8205273f606fb20fd445bec6c49a01  build.log
06fd86358aee0cedf65bf5f5f63918ef707a02c924bfe7b1024637b3a940bcc2  patch/lagRamses/amr_index.h
98ff6c0e620d9b8a6e78b43a1047e32821e24d62da9e23dd872a4a3120a329a4  patch/lagRamses/bimond_rational.f90' |sha256sum --strict --status -c -)
out=$base/builds/peak_z9_operands_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'One isolated build. Zero dumps or backups. 2 GiB allowance.' >policy.txt
show tools/peak_z9_operands.py >build.py
mkdir -p patch/lagRamses
cp "$src"/patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/lagRamses/
cp "$src"/{kernel,caller,wrapper,instrumented,sync}.o .
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version >compiler.txt
cmp compiler.txt "$src/compiler.txt"
/home/kjhan/miniconda3/bin/python -IsB build.py "$src" >build.log 2>&1
for tag in Z9_PREDICT Z9_STORED WIDE_TOTAL WIDE_WORK; do grep -aFq "$tag" ramses_final3d; done
diff -u --label original --label traced "$src/instrumented.f90" instrumented.f90 >trace.diff || test $? == 1
test -s trace.diff
sha256sum "$src"/{artifacts.sha256,build.log} instrumented.f90 patch/lagRamses/* *.o ramses_final3d >products.sha256
sha256sum revision.txt job.sbatch compiler.txt policy.txt build.py trace.diff products.sha256 >artifacts.sha256
echo Z9_OPERANDS_BUILT >COMPLETE
