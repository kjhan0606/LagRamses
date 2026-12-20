#!/bin/bash
#SBATCH --job-name=rar-fire-composite
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_composite_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_composite_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_composite.sbatch)
out=$base/rar_fire_composite_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static composite field only. No namelist, time stepping or RAMSES outputs. Two binary field tables. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_composite.py >task.py
src=$base/rar_fire_expand_1797057
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_expand_1797057/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_APERTURES_VERIFIED "$src/COMPLETE"
ln -s "$src"/m11b_native.npz .
ref=$base/rar_fire_fieldcheck_1797011
for h in inputs artifacts;do cmp "$ref/$h.sha256" <(show results/rar_fire_fieldcheck_1797011/$h.sha256);done
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_SOLVER_VERIFIED "$ref/COMPLETE"
show tools/rar_fire_nativefield.py >uniform.py
cmp uniform.py "$ref/native.py"
cp "$ref"/{reference.py,stencil.py} .
show results/rar_fire_equalforce_1797217/shells.csv >shells.csv
show results/rar_fire_equalforce_1797217/curves.csv >curves.csv
build=/gpfs/kjhan/RAR_QUMOND/builds/peak_morton_1775113
old=$base/ddo52_native_1775315
cmp "$old/inputs.sha256" <(show results/ddo52_native_1775315/inputs.sha256)
(cd "$old";grep -Fxq DDO52_FIELDS COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$old/native.f90" <(show tools/ddo52_native.f90)
cmp "$build/source/patch/lagRamses/qumond_composite.f90" <(git -C "$repo" show a8b242a9c8df4cd269d93841a8b49d09d15a00fc:patch/lagRamses/qumond_composite.f90)
cp "$old"/{native,native.f90} .
cp "$old/inputs.sha256" native.sha256
grep -E '  (native|native.f90)$' native.sha256 |sha256sum --strict --status -c -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
ulimit -s unlimited
echo "$2" >level.txt
sha256sum *.py *.npz *.csv native native.f90 native.sha256 level.txt revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$2" >solver.log
sed 's/[[:space:]]*$//' solver.log >progress.txt
test "$(grep -c SOLVE progress.txt)" -eq 4
test "$(grep -c BALANCE progress.txt)" -eq 2
sha256sum solver.log leaves.bin forces.bin >binary.sha256
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_COMPOSITE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt native.sha256 level.txt binary.sha256 measure.csv >artifacts.sha256
echo FIRE_COMPOSITE_VERIFIED >COMPLETE
