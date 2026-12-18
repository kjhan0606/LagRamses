#!/bin/bash
#SBATCH --job-name=rar-inner-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_inner_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_inner_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_inner_plot.sbatch")
out=$base/peak_inner_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_inner_plot.py" > plot.py
for pair in Parent:1777662 Zoom:1777663;do
    src=$base/peak_inner_increment_${pair#*:}
    (cd "$src"; grep -Fxq INNER_DIFFERENCES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cp "$src/inner.json" "${pair%:*}.json"
done
export MPLCONFIGDIR="$out/cache" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum job.sbatch revision.txt plot.py *.json inner.{pdf,png} > artifacts.sha256
echo INNER_PLOT_VERIFIED > COMPLETE
