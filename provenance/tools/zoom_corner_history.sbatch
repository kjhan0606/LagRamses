#!/bin/bash
#SBATCH --job-name=rar-corner-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_corner_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_corner_history_%j.err
set -Eeuo pipefail
module purge
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
prev=$base/analysis/zoom_corner_flux_1805105
src=$base/runs/zoom_gas_predictor_1805007/original
rev=${1:?source revision}
out=$base/analysis/zoom_corner_history_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_corner_history.sbatch")
(cd "$prev" && sha256sum --strict --status -c artifacts.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/zoom_corner_history.py" >measure.py
export OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB measure.py "$src" "$prev/corners.csv" >history.csv
sha256sum "$prev/corners.csv" >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum history.csv job.sbatch measure.py inputs.sha256 revision.txt >artifacts.sha256
echo COMPLETE >COMPLETE
