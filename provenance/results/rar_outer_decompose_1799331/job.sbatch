#!/bin/bash
#SBATCH --job-name=rar-decompose
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_decompose_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_decompose_%j.err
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
cmp "$0" <(show tools/rar_outer_decompose.sbatch)
out=$base/rar_outer_decompose_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Archived static forces only. No observed speeds or snapshots. Disk budget 64 MiB.' >policy.txt
show tools/rar_outer_decompose.py >task.py
for j in 0 1 2 3;do
    d=$base/rar_outer_nonlocal_1799307_$j
    grep -Fxq OUTER_NONLOCAL_VERIFIED "$d/COMPLETE"
    grep -Fxq e66e7dfa300c9f1249bcda1b3a4585a1c05c90f7 "$d/revision.txt"
    grep -Fxq "$j" "$d/index.txt"
    cmp "$d/job.sbatch" <(show tools/rar_outer_nonlocal.sbatch)
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$d/curves.csv" "curves$j.csv"
    cp "$d/pairs_out.csv" "pairs$j.csv"
done
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
sha256sum task.py job.sbatch *.csv *.txt "$base"/rar_outer_nonlocal_1799307_?/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq NONLOCAL_SUMMARY_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt changes.csv extra.pdf extra.png >artifacts.sha256
echo NONLOCAL_SUMMARY_VERIFIED >COMPLETE
