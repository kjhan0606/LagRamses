#!/bin/bash
#SBATCH --job-name=rar-angst-hi0
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_hi0_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_hi0_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_hi0.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_hi0_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
meta=provenance/results/vla_angst_metadata
git -C "$repo" archive "$rev" provenance/tools/{angst_hi0,vla_angst_metadata}.py "$meta/screen.csv" | tar -xf -
sha256sum "$meta/screen.csv" provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_hi0.py "/home/kjhan/BackUP/rar/data/vla_angst/hi_moment0_20261216" "$meta"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 maps.csv calibration.csv > artifacts.sha256
echo ANGST_HI0_AUDITED > COMPLETE
