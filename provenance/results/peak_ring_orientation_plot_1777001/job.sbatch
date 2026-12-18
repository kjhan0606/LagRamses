#!/bin/bash
#SBATCH --job-name=rar-ring-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_orientation_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_orientation_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_orientation_plot.sbatch")
out=$base/peak_ring_orientation_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_ring_orientation_plot.py" > plot.py
git -C "$repo" show "$rev:provenance/results/peak_ring_edge_1776944/summary.json" > base.json
ln -s "$base/peak_ring_orientation_1776992" base
ln -s "$base/peak_ring_orientation_1776993" full
for d in base full;do
    (cd "$d";grep -Fxq RING_ORIENTATION_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
done
sha256sum plot.py base.json {base,full}/{orientation.tsv,contrasts.npz} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 plot.py angular_shift.{png,pdf} > artifacts.sha256
echo RING_ANGLE_FIGURE_VERIFIED > COMPLETE
