#!/bin/bash
#SBATCH --job-name=rar-m11b-leaf
#SBATCH --partition=normal
#SBATCH --array=8,9
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_leaf_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_leaf_%A_%a.err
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
cmp "$0" <(show tools/rar_m11b_leaf.sbatch)
out=$base/rar_m11b_leaf_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static composite field only. No namelist, time stepping or RAMSES outputs. Two binary field tables. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_m11b_leaf.py >task.py
last=$SLURM_ARRAY_TASK_ID
case $last in
    8) d=rar_fire_composite_1797260;;
    9) d=rar_fire_composite_1797261;;
    *) exit 1;;
esac
ln -s "$base/$d" original
for h in inputs artifacts;do cmp "original/$h.sha256" <(show results/$d/$h.sha256);done
(cd original;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 binary.sha256)
cp original/{native,native.f90,native.sha256,uniform.py,reference.py,stencil.py} .
ln -s "$base/$d/m11b_native.npz" cells.npz
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
ulimit -s unlimited
echo "$last" >level.txt
sha256sum *.py *.npz original/binary.sha256 native native.f90 native.sha256 level.txt revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$last" >solver.log
sed 's/[[:space:]]*$//' solver.log >progress.txt
test "$(grep -c SOLVE progress.txt)" -eq 4
test "$(grep -c BALANCE progress.txt)" -eq 2
sha256sum solver.log leaves.bin forces.bin sample.npz >binary.sha256
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_LEAF_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt native.sha256 level.txt binary.sha256 >artifacts.sha256
echo M11B_LEAF_VERIFIED >COMPLETE
