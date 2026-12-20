#!/bin/bash
#SBATCH --job-name=rar-fire-recov
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_recovery_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_recovery_%j.err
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
cmp "$0" <(show tools/rar_fire_recovery.sbatch)
out=$base/rar_fire_recovery_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing static FIRE fields. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_recovery.py >task.py
export MPLCONFIGDIR="$out/mpl"
names=(m11h m11q m11b m11i m11e m11d)
for i in {0..5};do
    name=${names[$i]}
    array=1798000
    if [[ $i == 0 || $i == 3 ]];then array=1797997;fi
    src=$base/rar_fire_corebalance_${array}_$i
    grep -Fxq FIRE_CORE_BALANCE_VERIFIED "$src/COMPLETE"
    grep -Fxq b8516799d425c21ca07e6637af143b327600c774 "$src/revision.txt"
    cmp "$src/task.py" <(show tools/rar_fire_corebalance.py)
    cmp "$src/job.sbatch" <(show tools/rar_fire_corebalance.sbatch)
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for t in accel scores;do cp "$src/$t.csv" "${name}_$t.csv";done
done
show fire_core_momentum_plan_2026-12-21.md >plan.md
sha256sum *.py *.csv revision.txt job.sbatch policy.txt plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_CORE_RECOVERY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt primary.csv rar.csv variants.csv robustness.csv aggregate.csv rar.pdf rar.png recovery.pdf recovery.png >artifacts.sha256
echo FIRE_CORE_RECOVERY_VERIFIED >COMPLETE
