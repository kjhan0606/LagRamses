#!/bin/bash
#SBATCH --partition=normal
#SBATCH --job-name=rar-peak-plot
#SBATCH --time=00:05:00
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_field_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_field_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/peak_field_split_1772840
(cd "$src"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/peak_field_plot_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_field_plot.py" > peak_field_plot.py
MPLCONFIGDIR="$out" /home/kjhan/miniconda3/bin/python3 -B peak_field_plot.py "$src/summary.json"
sha256sum "$src/summary.json" > inputs.sha256
sha256sum revision.txt inputs.sha256 peak_response.pdf peak_response.png > artifacts.sha256
echo PLOT_COMPLETE > COMPLETE
