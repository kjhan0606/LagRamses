#!/bin/bash
#SBATCH --job-name=rar-z9-logcheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_log_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_log_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_log.sbatch)
src=$base/runs/peak_parent_z9_1790857
(cd "$src"
 grep -Fxq 5619937c8578cc11f13f83371b2a4cd5aeb7cacb revision.txt
 test -f FAILED && test ! -e COMPLETE || exit 1
 sha256sum --strict --status -c inputs.sha256 staged.sha256)
module purge && module load python/3.11
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$base/analysis/peak_z9_log_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Diagnostic of failed 1790857 only. No new dumps or backups. No admission. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch;echo "$rev" >revision.txt
ln -s "$src"/rank_*.log .
show tools/peak_z9_audit.py >audit.py
sha256sum rank_*.log "$src/inputs.sha256" "$src/output_00001/data_00001.h5" >sources.sha256
rc=0
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$src/tests:$src/provenance/tools" /home/kjhan/miniconda3/bin/python -sB audit.py parent9 diagnose_failed_parent || rc=$?
test "$rc" -eq 3
test -s precision.json
sha256sum precision.json policy.txt revision.txt job.sbatch audit.py sources.sha256 >artifacts.sha256
echo "FAILED_PARENT_DIAGNOSED_ONLY" >COMPLETE
