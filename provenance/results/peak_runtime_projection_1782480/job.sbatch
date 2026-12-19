#!/bin/bash
#SBATCH --job-name=rar-step-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_runtime_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_runtime_projection_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_runtime_projection_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_runtime_projection.sbatch")
cp "$0" job.sbatch
echo "$1" >revision.txt
git -C "$repo" show "$1:provenance/tools/peak_runtime_projection.py" >run.py
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB run.py >summary.json
sha256sum job.sbatch revision.txt run.py summary.json steps.tsv >artifacts.sha256
echo RUNTIME_PROJECTION_VERIFIED >COMPLETE
