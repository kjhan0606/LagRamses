#!/bin/bash
#SBATCH --job-name=rar-zsummary
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_zsummary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_zsummary_%j.err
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
cmp "$0" <(show tools/rar_fire_zsummary.sbatch)
out=$base/rar_fire_zsummary_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Archived static forces only. No observed speeds or snapshots. Disk budget 64 MiB.' >policy.txt
show tools/rar_fire_zsummary.py >task.py
for j in {0..7};do
    d=$base/rar_fire_zforce_1799603_$j
    grep -Fxq ZFORCE_VERIFIED "$d/COMPLETE"
    grep -Fxq f97e2499696950f08018c287135d0968fd91e595 "$d/revision.txt"
    cmp "$d/job.sbatch" <(show tools/rar_fire_zforce.sbatch)
    cmp "$d/task.py" <(show tools/rar_fire_zforce.py)
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$d/comparison.csv" "rings$j.csv"
    cp "$d/planes.csv" "planes$j.csv"
done
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
sha256sum task.py job.sbatch *.csv *.txt "$base"/rar_fire_zforce_1799603_?/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq ZSUMMARY_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt hosts.csv sample.csv paired.csv vertical.pdf vertical.png >artifacts.sha256
echo ZSUMMARY_VERIFIED >COMPLETE
