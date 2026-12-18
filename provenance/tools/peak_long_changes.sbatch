#!/bin/bash
#SBATCH --job-name=rar-long-diff
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_changes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_long_changes_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_long_changes.sbatch")
src=$base/analysis/peak_long_response_1774354
(cd "$src";grep -Fxq LONG_RESPONSE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/peak_long_changes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src/summary.json" source.json
ln -s "$src/forces.npz" .
git -C "$repo" show "$rev:provenance/tools/peak_long_changes.py" > changes.py
sha256sum revision.txt job.sbatch changes.py forces.npz source.json "$src/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB changes.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 summary.json > artifacts.sha256
echo LONG_CHANGES_VERIFIED > COMPLETE
