#!/bin/bash
#SBATCH --job-name=rar-cut13-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_plot.sbatch")
out=$base/peak_cut13_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_cut13_plot.py" > plot.py
for pair in triple:peak_triple_increment_1777761 pair:peak_cut13_compare_1778168 qn:peak_cut13_filter_1778206 l:peak_cut13_filter_1778205;do
    src=$base/${pair#*:}
    key=${pair%:*}
    (cd "$src";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    case "$key" in
        triple) grep -Fxq "TRIPLE_INCREMENT_VERIFIED" "$src/COMPLETE";;
        pair) grep -Fxq "CUT13_COMPARISON_VERIFIED pair" "$src/COMPLETE";;
        qn|l) grep -Fxq "CUT13_FILTER_VERIFIED $key" "$src/COMPLETE";;
    esac
    cp "$src/summary.json" "$key.json"
done
export MPLCONFIGDIR="$out/cache" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum job.sbatch revision.txt plot.py *.json sensitivity.{csv,pdf,png} > artifacts.sha256
echo CUT13_PLOT_VERIFIED > COMPLETE
