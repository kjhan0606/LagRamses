#!/bin/bash
#SBATCH --job-name=rar-flip-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_flip_plot.sbatch")
out=$base/peak_flip_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_flip_plot.py" > plot.py
git -C "$repo" show "$rev:provenance/results/peak_flip_response_1776123/summary.json" > response.json
git -C "$repo" show "$rev:provenance/results/peak_flip_response_1776122/summary.json" > forecast.json
src=$base/peak_flip_response_1777131
(cd "$src";grep -Fxq FLIP_HARMONICS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src/summary.json" harmonic.json
sha256sum plot.py *.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 plot.py growth.{png,pdf} > artifacts.sha256
echo GROWTH_FIGURE_VERIFIED > COMPLETE
