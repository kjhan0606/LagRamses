#!/bin/bash
#SBATCH --job-name=rar-g480-count
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_count_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_count_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_count.sbatch")
root=$base/analysis/g480_count_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$rev" > revision.txt
cp "$0" job.sbatch
ref=provenance/results/g480_reader_1758652
git -C "$repo" archive "$rev" provenance/tools "$ref" | tar -xf -
sha256sum "$ref/reader.json" "$ref/effective.nml" > parents.sha256
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB -c 'import sys
sys.path.insert(0,"provenance/tools")
from g480_growth import regression, config
regression()
assert config(64)==config().replace("nstepmax=2","nstepmax=64")
print(config(64),end="")' > proposed.nml
sha256sum revision.txt job.sbatch parents.sha256 proposed.nml > artifacts.sha256
echo G480_COUNT_TEST > COMPLETE
