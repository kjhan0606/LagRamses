#!/bin/bash
#SBATCH --job-name=peak-q320-timing
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_timing_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_timing_%j.err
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
cmp "$0" <(show tools/peak_q320_timing.sbatch)
out=$base/peak_q320_timing_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Measure completed steps in a copy of the log. No simulation, dump or backup.' >policy.txt
root=/gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1789313
(cd "$root";sha256sum --strict --status -c inputs.sha256 approved.sha256)
cmp "$root"/effective.nml /gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1796032/effective.nml
cp "$root"/{parent.log,parent.json,rank_0.log} .
cmp parent.log "$root"/parent.log
show tools/peak_q320_timing.py >task.py
sha256sum task.py job.sbatch policy.txt revision.txt *.log parent.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq TIMING_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt steps.csv forecast.json >artifacts.sha256
echo TIMING_VERIFIED >COMPLETE
