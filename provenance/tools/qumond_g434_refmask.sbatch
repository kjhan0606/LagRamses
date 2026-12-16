#!/bin/bash
#SBATCH --job-name=rar-q-g434-refmask
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_refmask_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_refmask_%j.err

set -euo pipefail
umask 077
source_dir=${1:?staged analysis source required}
root=/gpfs/kjhan/RAR_QUMOND
parent=$root/runs/qumond_g434_sources_1763642
run=$root/analysis/qumond_g434_refmask_${SLURM_JOB_ID:?}
mkdir -p "$root/analysis"
mkdir "$run"
cd "$run"
cp "$source_dir"/{qumond_g434_refmask.py,qumond_g434_refmask.sbatch,revision.txt} .
test -s "$parent/COMPLETE"
(
    cd "$parent"
    sha256sum --strict -c inputs.sha256 parents.sha256 artifacts.sha256 checkpoint.sha256
) > checkpoint-verification.txt
cp "$parent"/{checkpoint.sha256,summary.json} .
printf '%s\n' "$parent/output_00001/data_00001.h5" > checkpoint-path.txt
levelmin=$(sed -nE 's/^[[:space:]]*levelmin[[:space:]]*=[[:space:]]*([0-9]+)[[:space:]]*[,!]?.*$/\1/p' "$parent/effective.nml")
export OPENBLAS_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B qumond_g434_refmask.py \
    "$parent/output_00001/data_00001.h5" density-mask.csv --levelmin "$levelmin"
sha256sum qumond_g434_refmask.py qumond_g434_refmask.sbatch revision.txt \
    checkpoint-verification.txt checkpoint.sha256 checkpoint-path.txt summary.json density-mask.csv \
    > artifacts.sha256
printf '%s\n' "$SLURM_JOB_ID" > COMPLETE
