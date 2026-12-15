#!/bin/bash
#SBATCH --job-name=rar-g480-replay
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_replay_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_replay.sbatch")
root=$base/analysis/g480_replay_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
ref=provenance/results/g480_members_1758840
git -C "$repo" archive "$rev" provenance/tools "$ref" provenance/results/g480_reader_1758652 provenance/results/g480_evolve_1758757 | tar -xf -
(cd "$ref"; sha256sum -c --status artifacts.sha256)
py=/home/kjhan/miniconda3/bin/python
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -EB provenance/tools/g480_series12.py test > proposed.nml
env -u LD_LIBRARY_PATH "$py" -EB provenance/tools/g480_match.py --test
sha256sum revision.txt job.sbatch proposed.nml > artifacts.sha256
echo G480_REPLAY_ONLY > COMPLETE
