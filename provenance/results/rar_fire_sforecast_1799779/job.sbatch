#!/bin/bash
#SBATCH --job-name=rar-sforecast
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_sforecast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_sforecast_%j.err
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
cmp "$0" <(show tools/rar_fire_sforecast.sbatch)
out=$base/rar_fire_sforecast_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Archived static forces only. No observed speeds or snapshots. Disk budget 64 MiB.' >policy.txt
show tools/rar_fire_sforecast.py >task.py
d=$base/rar_fire_splitscore_1799771
grep -Fxq SPLIT_SCORE_VERIFIED "$d/COMPLETE"
grep -Fxq 9bd447200ad737756f07e1333253f128d3fc5cca "$d/revision.txt"
cmp "$d/task.py" <(show tools/rar_fire_splitscore.py)
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{trials,best,checks}.csv .
sha256sum task.py job.sbatch *.csv *.txt "$d"/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq SPLIT_FORECAST_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt predictions.csv summary.csv >artifacts.sha256
echo SPLIT_FORECAST_VERIFIED >COMPLETE
