#!/bin/bash
#SBATCH --job-name=rar-hgblur
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgblur_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgblur_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgblur.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgblur_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgblur,hgq,lvhis_na,analyze_qumond_spherical_reference}.py provenance/results/{hgmask_1762207,hgtan_1762213,hgunit_1762228}/{summary.csv,parents.sha256} provenance/results/hgphot_inputs/phot.csv provenance/results/hgphot_1762155/cases.csv provenance/results/hgq_1762368/{artifacts.sha256,forces.npz} provenance/results/hgpml_1762402/{components.npz,cases.csv,artifacts.sha256} | tar -xf -
maps=/home/kjhan/BackUP/rar/data/halogas
grep -h '  /' provenance/results/*/parents.sha256 | sort -u > parents.sha256
test "$(grep -c '  /' parents.sha256)" = 8
(cd provenance/results/hgpml_1762402 && sha256sum -c --ignore-missing artifacts.sha256)
(cd provenance/results/hgq_1762368 && sha256sum -c --ignore-missing artifacts.sha256)
sha256sum provenance/results/hgpml_1762402/components.npz provenance/results/hgq_1762368/forces.npz provenance/results/*/*.csv >> parents.sha256
sha256sum -c --status parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgblur.py "$maps"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv bends.npz > artifacts.sha256
echo HGBLUR_COMPLETE > COMPLETE
