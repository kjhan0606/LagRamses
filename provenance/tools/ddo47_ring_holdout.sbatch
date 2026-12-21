#!/bin/bash
#SBATCH --job-name=rar-d47-holdout
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:04:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_hold_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_hold_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo47_ring_holdout.sbatch")
root=/gpfs/kjhan/RAR_QUMOND/analysis/ddo47_hold_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
git -C "$repo" archive "$rev" provenance/tools/ddo47_ring_holdout.py provenance/results/ddo47_ringmock_1804580 | tar xf -
data=provenance/results/ddo47_ringmock_1804580
(cd "$data" && awk '$2=="R.npz" || $2=="NA.npz"' artifacts.sha256 | sha256sum -c)
echo "$rev" > revision.txt
/home/kjhan/miniconda3/bin/python -sB provenance/tools/ddo47_ring_holdout.py "$data"
sha256sum holdout.csv revision.txt > artifacts.sha256
touch COMPLETE
