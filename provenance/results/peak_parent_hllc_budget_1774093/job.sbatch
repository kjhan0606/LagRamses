#!/bin/bash
#SBATCH --job-name=rar-hllc-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_budget_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_budget.sbatch")
src=$base/analysis/peak_parent_hllc_trace_1773676
(cd "$src";grep -Fxq HLLC_TRACE_PARSED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
mkdir "$base/analysis/peak_parent_hllc_budget_$SLURM_JOB_ID"
cd "$base/analysis/peak_parent_hllc_budget_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
cp "$src"/{events.txt,summary.json} .
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_budget.py" > budget.py
original=$base/runs/peak_parent_qepoch_1772914/rank_12.log
grep 'godunov+sync lev= 8 eint_min= -5.233E-14 neg= *1 d= *9.103E-01' "$original" > original.txt
sha256sum summary.json events.txt original.txt job.sbatch revision.txt budget.py "$src/artifacts.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -B budget.py > budget.json
sha256sum --strict --status -c inputs.sha256
sha256sum budget.json original.txt job.sbatch revision.txt inputs.sha256 > artifacts.sha256
echo HLLC_BUDGET_VERIFIED > COMPLETE
