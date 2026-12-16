#!/bin/bash
#SBATCH --job-name=rar-fdm-composite-kinetic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_composite_kinetic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_composite_kinetic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_composite_kinetic.sbatch")
root=$base/runs/fdm_composite_kinetic_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{fdm_composite_kinetic,analyze_qumond_spherical_reference}.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/fdm_composite_kinetic.py > kinetic.json
sha256sum job.sbatch revision.txt provenance/tools/*.py kinetic.json > artifacts.sha256
echo FDM_COMPOSITE_KINETIC_MEASURED > COMPLETE
