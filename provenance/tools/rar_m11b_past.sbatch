#!/bin/bash
#SBATCH --job-name=rar-m11b-past
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_past_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_past_%j.err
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
cmp "$0" <(show tools/rar_m11b_past.sbatch)
out=$base/rar_m11b_past_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read pinned gas phase space from snapshots 598 and 599 at 5 to 13 kpc. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_m11b_past.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
d=rar_fire_series_1797976_2
use "$d"
cp "$base/$d"/{host.json,summary.json,old.tsv,remote.py,times.txt,native.py,reference.py,stencil.py} .
ln -s "$base/$d/cells.npz" .
show results/$d/task.py >series.py
show results/$d/moments.csv >previous.csv
show results/$d/ranges.tsv >previous.tsv
show fire_m11b_crossing_plan_2026-12-21.md >plan.md
sha256sum *.py *.npz *.json *.txt job.sbatch *.tsv *.csv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py m11b >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_PAST_VERIFIED progress.txt
sha256sum past.npz >data.sha256
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt ranges.tsv data.sha256 >artifacts.sha256
echo M11B_PAST_VERIFIED >COMPLETE
