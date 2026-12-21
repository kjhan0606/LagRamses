#!/bin/bash
#SBATCH --job-name=rar-t14-source
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_source_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_source_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tier_source.sbatch)
out=$base/analysis/peak_tier_source_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Archived particle origins only. No new simulations or snapshots. Allowance 128 MiB." >policy.txt
show tools/peak_tier_source.py >task.py
show results/peak_idtrace_1799921/origins.csv >origins.csv
show results/peak_tier_origin_1800106/summary.json >prior.json
for id in peak_idtrace_1799921 peak_tier_origin_1800106; do
    (cd "$base/analysis/$id";test ! -e FAILED
     cmp artifacts.sha256 <(show "results/$id/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256)
done
cmp origins.csv "$base/analysis/peak_idtrace_1799921/origins.csv"
cmp prior.json "$base/analysis/peak_tier_origin_1800106/summary.json"
sha256sum job.sbatch revision.txt policy.txt task.py origins.csv prior.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 source.csv summary.json >artifacts.sha256
echo TIER_SOURCE_VERIFIED >COMPLETE
