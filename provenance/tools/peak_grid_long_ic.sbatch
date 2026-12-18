#!/bin/bash
#SBATCH --job-name=rar-grid-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=5G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_grid_long_ic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_grid_long_ic.sbatch")
root=$base/initial_conditions/peak_grid_long_ic_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root";cd "$root"
echo "$1" >revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$1:provenance/tools/peak_grid_long_ic.py" >run.py
ln -s "$base/runs/peak_parent_qepoch_minmod_minuslong_1777188" original
(cd original;grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
sha256sum run.py original/ic8/ic_* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB run.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum ic{6,7}/ic_* > fields.sha256
sha256sum revision.txt job.sbatch inputs.sha256 summary.json fields.sha256 > artifacts.sha256
echo GRID_LONG_IC_VERIFIED > COMPLETE
