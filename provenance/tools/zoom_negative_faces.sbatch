#!/bin/bash
#SBATCH --job-name=rar-negative-faces
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/negative_faces_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/negative_faces_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/zoom_gas_predictor_1805007/original
rev=${1:?source revision}
out=$base/analysis/zoom_negative_faces_${SLURM_JOB_ID:?}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_negative_faces.sbatch")
mkdir "$out"
cd "$out"
git -C "$repo" show "$rev:provenance/tools/zoom_negative_faces.py" >measure.py
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$src"/composite_epoch_00051_rank0000{1,2}_leaf.tsv "$src"/gravity_kicks_00025_rank0000{1,2}.tsv >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB measure.py "$src" >result.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch measure.py revision.txt inputs.sha256 result.json >artifacts.sha256
echo COMPLETE >COMPLETE
