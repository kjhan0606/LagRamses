#!/bin/bash
#SBATCH --job-name=rar-hgqfit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgqfit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgqfit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgqfit.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgqfit_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgqfit,lvhis_na}.py provenance/results/{hgz_1762299,hgq_1762368}/{forces.npz,cases.csv,artifacts.sha256} | tar -xf -
(cd provenance/results/hgq_1762368 && sha256sum -c --ignore-missing artifacts.sha256)
(cd provenance/results/hgz_1762299 && sha256sum -c --ignore-missing artifacts.sha256)
sha256sum provenance/results/{hgz_1762299,hgq_1762368}/{forces.npz,cases.csv} > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgqfit.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv > artifacts.sha256
echo HGQFIT_COMPLETE > COMPLETE
