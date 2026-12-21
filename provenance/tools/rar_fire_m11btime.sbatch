#!/bin/bash
#SBATCH --job-name=rar-m11btime
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_m11btime_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_m11btime_%j.err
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
cmp "$0" <(show tools/rar_fire_m11btime.sbatch)
out=$base/rar_fire_m11btime_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read public snapshot 598 in memory, compare to the archived 600 aperture. No new simulation, snapshots, observed velocities or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_m11btime.py >task.py
d=$base/rar_fire_series_1797976_2
grep -Fxq FIRE_SERIES_VERIFIED "$d/COMPLETE"
for name in inputs artifacts;do cmp "$d/$name.sha256" <(show results/rar_fire_series_1797976_2/$name.sha256);done
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{native.py,reference.py,stencil.py,remote.py,host.json,summary.json,old.tsv,times.txt,moments.csv} .
ln -s "$d/cells.npz" .
cp "$d/ranges.tsv" previous.tsv
show results/rar_fire_extended_1797098/extended.csv >core.csv
show fire_m11b_time_plan_2026-12-21.md >plan.md
sha256sum *.py *.csv *.npz *.txt *.tsv *.json plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_TIME_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt ranges.tsv audit.json evolution.csv fields.csv >artifacts.sha256
echo M11B_TIME_VERIFIED >COMPLETE
