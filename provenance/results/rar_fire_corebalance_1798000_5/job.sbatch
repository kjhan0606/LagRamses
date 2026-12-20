#!/bin/bash
#SBATCH --job-name=rar-fire-cbal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=5G
#SBATCH --time=00:06:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_corebalance_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_corebalance_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_corebalance.sbatch)
out=$base/rar_fire_corebalance_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test the FIRE Core radial momentum budget. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_corebalance.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
idx=$SLURM_ARRAY_TASK_ID
names=(m11h m11q m11b m11i m11e m11d)
name=${names[$idx]}
d=rar_fire_donorgas_1797763
use "$d"
cp "$base/$d"/{native,reference,stencil}.py .
ln -s "$base/$d/$name.npz" cells.npz
show results/rar_fire_timeterm_1797958/evolution.csv >pilot.csv
show fire_core_momentum_plan_2026-12-21.md >plan.md
verify(){
    local src=$base/$1
    grep -Fxq "$2" "$src/revision.txt"
    grep -Fxq "$3" "$src/COMPLETE"
    cmp "$src/task.py" <(show "tools/rar_fire_$4.py")
    cmp "$src/job.sbatch" <(show "tools/rar_fire_$4.sbatch")
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
f=rar_fire_coreforce_1797985_$idx
verify "$f" 80f3d84e4f2ccf477c3751a274eafa332750f5f9 FIRE_CORE_FORCES_VERIFIED coreforce
cp "$base/$f/fields.csv" .
if [[ "$idx" == 0 ]];then
    e=rar_fire_energy_1797885
    use "$e"
    show results/rar_fire_moments_1797916/moments.csv >moments.csv
else
    e=rar_fire_series_1797976_$idx
    verify "$e" 3e38facba365af298575daee595af020b2227931 FIRE_SERIES_VERIFIED series
    grep -Fxq "$name" "$base/$e/label.txt"
    cmp cells.npz "$base/$e/cells.npz"
    cp "$base/$e/moments.csv" .
fi
(cd "$base/$e";sha256sum --strict --status -c energy.sha256)
ln -s "$base/$e/energy.npy" .
sha256sum *.py *.csv *.npz *.npy revision.txt job.sbatch policy.txt plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$name" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_CORE_BALANCE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt accel.csv scores.csv >artifacts.sha256
echo FIRE_CORE_BALANCE_VERIFIED >COMPLETE
