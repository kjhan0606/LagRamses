#!/bin/bash
#SBATCH --job-name=rar-ddo52-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo52_mean_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo52_mean_response_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/plot_ddo52_mean_response.sbatch")
root=$base/plot_ddo52_mean_response_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/plot_ddo52_mean_response.py" > run.py
[[ $2 =~ ^[0-9]+$ ]]
src=$base/ddo52_mean_response_$2
(cd "$src";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256;sha256sum -c --status maps.sha256)
cp "$src"/{mean.csv,radial.csv} .
git -C "$repo" show "$1:provenance/results/ddo52_stellar_source_20261203/summary.json" > summary.json
sha256sum summary.json *.csv job.sbatch revision.txt run.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=$root/mpl
/home/kjhan/miniconda3/bin/python -B run.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum analysis.log speeds.csv response.pdf response.png inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
