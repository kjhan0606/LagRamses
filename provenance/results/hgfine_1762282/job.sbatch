#!/bin/bash
#SBATCH --job-name=rar-hgfine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgfine_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgfine_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgfine.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgfine_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgcore,lvhis_na}.py provenance/results/{hgmask_1762207,hgtan_1762213,hgunit_1762228}/{summary.csv,parents.sha256} provenance/results/hgphot_inputs/phot.csv provenance/results/hgphot_1762155/cases.csv provenance/results/hgmatch_1762246/{forces.npz,artifacts.sha256} provenance/results/hgcore_1762281/{forces.npz,cases.csv,artifacts.sha256} | tar -xf -
maps=/home/kjhan/BackUP/rar/data/halogas
grep -h '  /' provenance/results/*/parents.sha256 | sort -u > parents.sha256
test "$(grep -c '  /' parents.sha256)" = 8
(cd provenance/results/hgmatch_1762246 && sha256sum -c --ignore-missing artifacts.sha256)
(cd provenance/results/hgcore_1762281 && sha256sum -c --ignore-missing artifacts.sha256)
sha256sum provenance/results/hgcore_1762281/forces.npz provenance/results/hgmatch_1762246/forces.npz provenance/results/*/*.csv >> parents.sha256
sha256sum -c --status parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgcore.py "$maps" fine
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv changes.csv forces.npz > artifacts.sha256
echo HGFINE_COMPLETE > COMPLETE
