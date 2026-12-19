#!/bin/bash
#SBATCH --job-name=rar-gap-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gap_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gap_plot_%j.err
set -Eeuo pipefail
module purge
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gap_plot.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_gap_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_gap_plot.py" >plot.py
git -C "$repo" show "$rev:provenance/results/peak_gap_history_1790715/summary.json" >summary.json
cmp summary.json ../peak_gap_history_1790715/summary.json
sha256sum revision.txt job.sbatch plot.py summary.json >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch growth.pdf growth.png >artifacts.sha256
echo GAP_PLOT_VERIFIED >COMPLETE
