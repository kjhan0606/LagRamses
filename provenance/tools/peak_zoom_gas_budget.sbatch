#!/bin/bash
#SBATCH --job-name=rar-gas-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_gas_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_gas_budget_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_zoom_gas_budget.sbatch")
out=$base/analysis/peak_zoom_gas_budget_$SLURM_JOB_ID
mkdir "$out";cd "$out"
ln -s "$base/runs/peak_dual_series_1782177" src
(cd src;grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 full.sha256)
cp "$0" job.sbatch
echo "$1" >revision.txt
git -C "$repo" show "$1:provenance/tools/peak_zoom_gas_budget.py" >run.py
sha256sum src/{artifacts,full}.sha256 >inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB run.py >summary.json
sha256sum job.sbatch revision.txt run.py steps.tsv inputs.sha256 summary.json >artifacts.sha256
echo ZOOM_GAS_BUDGET_VERIFIED >COMPLETE
