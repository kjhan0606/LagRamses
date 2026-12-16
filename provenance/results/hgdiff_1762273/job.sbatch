#!/bin/bash
#SBATCH --job-name=rar-hgdiff
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgdiff_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgdiff_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgdiff.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgdiff_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgdiff,n13bounds,lvhis_na}.py provenance/results/hgmatch_1762246/{forces.npz,cases.csv,artifacts.sha256} provenance/results/hgframe_1762258/{cases.csv,artifacts.sha256} | tar -xf -
(cd provenance/results/hgmatch_1762246 && sha256sum -c --ignore-missing artifacts.sha256)
(cd provenance/results/hgframe_1762258 && sha256sum -c --ignore-missing artifacts.sha256)
sha256sum provenance/results/hgframe_1762258/cases.csv provenance/results/hgmatch_1762246/{forces.npz,cases.csv} > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgdiff.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv joint.csv > artifacts.sha256
echo HGDIFF_COMPLETE > COMPLETE
