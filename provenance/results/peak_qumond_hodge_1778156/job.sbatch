#!/bin/bash
#SBATCH --job-name=rar-qumond-hodge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=32G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qumond_hodge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qumond_hodge_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/peak_dual_series_1776625
out=$base/analysis/peak_qumond_hodge_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_qumond_hodge.sbatch")
(cd "$src";grep -Fxq DUAL_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$src/output_00001/data_00001.h5" data.h5
cp "$src/output_00001/info_00001.txt" info.txt
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" archive "$1" provenance/tools | tar xf -
sha256sum job.sbatch revision.txt info.txt target.json provenance/tools/{peak_qumond_hodge,peak_uniform_force,g434_matched_density}.py "$src/full.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_qumond_hodge.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt info.txt target.json inputs.sha256 summary.json > artifacts.sha256
echo PEAK_QUMOND_HODGE_VERIFIED > COMPLETE
