#!/bin/bash
#SBATCH --job-name=rar-corner-flux
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_corner_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_corner_flux_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prev=$base/analysis/zoom_dense_closure_1805102
rev=${1:?source revision}
out=$base/analysis/zoom_corner_flux_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_corner_flux.sbatch")
(cd "$prev" && sha256sum --strict --status -c artifacts.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/zoom_corner_flux.py" >measure.py
files=("$prev/run/faces.tsv" "$prev/run/composite_epoch_00051_rank00002_leaf.tsv" "$prev/run/gravity_kicks_00025_rank00002.tsv")
sha256sum "${files[@]}" >inputs.sha256
export OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB measure.py "${files[@]}" >corners.csv
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch measure.py corners.csv inputs.sha256 >artifacts.sha256
echo COMPLETE >COMPLETE
