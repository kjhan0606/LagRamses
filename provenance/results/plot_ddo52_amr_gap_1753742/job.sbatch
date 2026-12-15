#!/bin/bash
#SBATCH --job-name=rar-ddo52-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo52_amr_gap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo52_amr_gap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/plot_ddo52_amr_gap.sbatch")
root=$base/analysis/plot_ddo52_amr_gap_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
[[ $2 =~ ^[0-9]+$ ]]
p=$base/analysis/ddo52_amr_gap_$2
(cd "$p";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
cp "$p"/{extent128.json,extent256.json,gaps.csv} .
git -C "$repo" show "$1:provenance/tools/plot_ddo52_amr_gap.py" > plot.py
sha256sum *.json gaps.csv job.sbatch revision.txt plot.py > inputs.sha256
export MPLCONFIGDIR="$root/mpl" OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B plot.py
sha256sum ddo52.pdf ddo52.png inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
