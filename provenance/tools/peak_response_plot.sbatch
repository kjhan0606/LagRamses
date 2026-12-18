#!/bin/bash
#SBATCH --job-name=rar-vel-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_response_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_response_plot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_response_plot.sbatch")
out=$base/peak_response_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_response_plot.py" > plot.py
for pair in triple:peak_triple_increment_1777761 velocity:peak_velocity_response_1777943 paired:peak_common_increment_1777754 cosmology:peak_common_increment_1777577;do
    src=$base/${pair#*:}
    (cd "$src";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cp "$src/summary.json" "${pair%:*}.json"
done
export MPLCONFIGDIR="$out/cache" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum job.sbatch revision.txt plot.py *.json comparison.csv response.{pdf,png} > artifacts.sha256
echo RESPONSE_PLOT_VERIFIED > COMPLETE
