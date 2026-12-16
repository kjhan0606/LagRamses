#!/bin/bash
#SBATCH --job-name=rar-ddbudget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddbudget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddbudget_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddbudget.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ddbudget_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddbudget.py provenance/results/ddwork_1762752/{summary.csv,artifacts.sha256} provenance/results/ddo154_fixed_source_inputs_20261202/source_contract.json | tar -xf -
(cd provenance/results/ddwork_1762752 && sha256sum -c --ignore-missing artifacts.sha256)
cp provenance/results/ddwork_1762752/summary.csv .
cp provenance/results/ddo154_fixed_source_inputs_20261202/source_contract.json .
sha256sum summary.csv source_contract.json > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl" PYTHONOPTIMIZE=0
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ddbudget.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv source_contract.json budget.csv > artifacts.sha256
echo DDBUDGET_COMPLETE > COMPLETE
