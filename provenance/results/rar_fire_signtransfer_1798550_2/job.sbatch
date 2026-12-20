#!/bin/bash
#SBATCH --job-name=rar-fire-strans
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-6%4
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_signtransfer_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_signtransfer_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_signtransfer.sbatch)
out=$base/rar_fire_signtransfer_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Test m11b sign measurements across the existing simulated FIRE gas maps. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_fire_signtransfer.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_m11b_sign_1798509
use "$d"
(cd "$base/$d";sha256sum --strict --status -c data.sha256)
ln -s "$base/$d/scores.npz" .
cp "$base/$d"/{native,reference,stencil,observation,photo}.py .
cp "$base/$d"/{comparisons,extended,force_checks,projected,trials,views}.csv .
d=rar_fire_donorgas_1797763
use "$d"
host=(m11b m11c m11d m11e m11h m11q m11v)
ln -s "$base/$d/${host[$SLURM_ARRAY_TASK_ID]}.npz" .
cp "$base/$d"/{core,m11c,m11q,m11v,rotation,oldviews,m11q_views,m11v_views,m11c_views}.csv .
show results/rar_p2_firepopulation_1797459/radii.csv >radii.csv
show fire_sign_transfer_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.txt job.sbatch *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$SLURM_ARRAY_TASK_ID" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_TRANSFER_SIGN_VERIFIED progress.txt
sha256sum trials_out.npz >data.sha256
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt support.csv data.sha256 >artifacts.sha256
echo FIRE_TRANSFER_SIGN_VERIFIED >COMPLETE
