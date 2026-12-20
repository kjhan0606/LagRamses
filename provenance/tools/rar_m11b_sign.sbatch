#!/bin/bash
#SBATCH --job-name=rar-m11b-sign
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_sign_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_sign_%j.err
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
cmp "$0" <(show tools/rar_m11b_sign.sbatch)
out=$base/rar_m11b_sign_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Project the FIRE m11b gas, two static forces and a constant acceleration control. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m11b_sign.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_localrar_1797323
use "$d"
cp "$base/$d"/{native,reference,stencil,pairs,observation,photo}.py .
cp "$base/$d"/{candidates,comparisons,extended,force_checks,projected,trials,views}.csv .
ln -s "$base/$d"/{m11b_native,maps,local}.npz .
show results/rar_fire_localforce_1797881/local.csv >local.csv
show fire_m11b_sign_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.txt job.sbatch *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_SIGN_VERIFIED progress.txt
sha256sum scores.npz >data.sha256
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt sign.csv data.sha256 >artifacts.sha256
echo M11B_SIGN_VERIFIED >COMPLETE
