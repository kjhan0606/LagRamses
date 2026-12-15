#!/bin/bash
#SBATCH --job-name=rar-g480-transfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_transfer.sbatch")
root=$base/analysis/g480_transfer_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
p=$base/analysis/g480_gas_${2:?}
grep -Fxq G480_GAS_ONLY "$p/COMPLETE"
(cd "$p"; sha256sum -c --status artifacts.sha256 parents.sha256)
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
sha256sum "$p/checks.csv" "$p/responses.csv" > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_transfer.py "$p" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 transfer.csv summary.txt > artifacts.sha256
echo G480_TRANSFER_ONLY > COMPLETE
