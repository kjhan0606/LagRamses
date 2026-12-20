#!/bin/bash
#SBATCH --job-name=rar-fire-maptest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_maptest_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_maptest_%j.err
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
cmp "$0" <(show tools/rar_fire_maptest.sbatch)
out=$base/rar_fire_maptest_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing static FIRE fields. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_maptest.py >task.py
export MPLCONFIGDIR="$out/mpl"
names=(m11h m11q m11b m11i m11e m11d)
for i in {0..5};do
    name=${names[$i]}
    array=1798045
    if [[ $i == 1 ]];then array=1798053;fi
    src=$base/rar_fire_projectedstress_${array}_$i
    grep -Fxq FIRE_PROJECTED_SUPPORT_VERIFIED "$src/COMPLETE"
    grep -Fxq 52b3045dfb21bd8897172763a7c37d8dee45977e "$src/revision.txt"
    cmp "$src/task.py" <(show tools/rar_fire_projectedstress.py)
    cmp "$src/job.sbatch" <(show tools/rar_fire_projectedstress.sbatch)
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for t in views profiles;do cp "$src/$t.csv" "${name}_$t.csv";done
done
show fire_core_momentum_plan_2026-12-21.md >plan.md
sha256sum *.py *.csv revision.txt job.sbatch policy.txt plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MAPS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt sample.csv slopes.csv selected.csv maps.pdf maps.png >artifacts.sha256
echo FIRE_MAPS_VERIFIED >COMPLETE
