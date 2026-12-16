#!/bin/bash
#SBATCH --job-name=rar-g480-depth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_depth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_depth_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_depth.sbatch")
root=$base/analysis/g480_depth_${SLURM_JOB_ID:?}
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
parent=$base/runs/g480_growth_1760858
grep -Fxq runner=740967511a8d3a93da845ac390692368942d8880 "$parent/revision.txt"
n=${2:?steps}
(cd "$parent"; sha256sum -c --status inputs.sha256)
sha256sum "$parent/inputs.sha256" > parents.sha256
if [[ "$n" == 64 ]]; then
    grep -Fxq G480_GROWTH "$parent/COMPLETE"
    (cd "$parent"; sha256sum -c --status artifacts.sha256)
    sha256sum "$parent/artifacts.sha256" >> parents.sha256
fi
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/g480_depth.py "$parent" "$n"
read -r bytes hash < prefix.txt
test "$(head -c "$bytes" "$parent/run.log" | sha256sum | cut -d' ' -f1)" = "$hash"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 depth.csv prefix.txt > artifacts.sha256
echo G480_DEPTH_ONLY > COMPLETE
