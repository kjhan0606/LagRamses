#!/bin/bash
#SBATCH --job-name=rar-hgswap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgswap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgswap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgswap.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgswap_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgswap,hgz,lvhis_na}.py provenance/results/{hgmask_1762207,hgtan_1762213,hgunit_1762228}/{summary.csv,parents.sha256} provenance/results/hgphot_inputs/phot.csv provenance/results/hgphot_1762155/cases.csv provenance/results/{hgcore_1762281,hgfine_1762282,hgz_1762299}/{forces.npz,artifacts.sha256} | tar -xf -
maps=/home/kjhan/BackUP/rar/data/halogas
grep -h '  /' provenance/results/*/parents.sha256 | sort -u > parents.sha256
test "$(grep -c '  /' parents.sha256)" = 8
for dir in provenance/results/{hgcore_1762281,hgfine_1762282,hgz_1762299}; do
    (cd "$dir" && sha256sum -c --ignore-missing artifacts.sha256)
done
sha256sum provenance/results/*/forces.npz provenance/results/*/*.csv >> parents.sha256
sha256sum -c --status parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgz.py "$maps" plummer
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgswap.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv pairs.csv swap.csv forces.npz > artifacts.sha256
echo HGSWAP_COMPLETE > COMPLETE
