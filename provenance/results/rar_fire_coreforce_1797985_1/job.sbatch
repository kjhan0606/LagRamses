#!/bin/bash
#SBATCH --job-name=rar-fire-coreforce
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_coreforce_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_coreforce_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_coreforce.sbatch)
out=$base/rar_fire_coreforce_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Reconstruct 3D static FIRE fields at the gas positions. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_coreforce.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_donorgas_1797763
use "$d"
names=(m11h m11q m11b m11i m11e m11d)
name=${names[$SLURM_ARRAY_TASK_ID]}
show fire_core_momentum_plan_2026-12-21.md >plan.md
cp "$base/$d"/{native,reference,stencil}.py .
ln -s "$base/$d/$name.npz" cells.npz
profile=core
if [[ "$name" == m11q ]];then profile=m11q;fi
cp "$base/$d/$profile.csv" profile.csv
show results/rar_fire_radbudget_1797897/budget.csv >pilot.csv
sha256sum *.py *.csv *.npz revision.txt job.sbatch policy.txt plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$name" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_CORE_FORCES_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt fields.csv >artifacts.sha256
echo FIRE_CORE_FORCES_VERIFIED >COMPLETE
