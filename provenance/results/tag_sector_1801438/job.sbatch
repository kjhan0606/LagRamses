#!/bin/bash
#SBATCH --job-name=rar-sector-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_sector_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_sector_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/tag_sector_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/tag_sector.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/runs/peak_origin9_q_oSa72QFt/ic8" ic8
show results/peak_origin_overlap_1798876/inputs.sha256 | sed -n 's@  q/ic8/ic_deltab$@  ic8/ic_deltab@p' >gas.sha256
test "$(wc -l <gas.sha256)" -eq 1
sha256sum --strict --status -c gas.sha256
show results/peak_hard_cone_1801234/summary.json >geometry.json
show results/tag_freeze_1801400/budget.csv >budget.csv
show results/tag_cdm_1801415/sources.npz >sources.npz
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show tools/tag_sector.py >measure.py
/home/kjhan/miniconda3/bin/python -sB measure.py >summary.json
sha256sum budget.csv sources.npz geometry.json >inputs.sha256
sha256sum revision.txt job.sbatch gas.sha256 inputs.sha256 *.py summary.json sectors.csv >artifacts.sha256
echo SECTOR_BUDGETS_VERIFIED >COMPLETE
