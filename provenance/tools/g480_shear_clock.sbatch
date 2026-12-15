#!/bin/bash
#SBATCH --job-name=rar-g480-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_shear_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_shear_clock_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_shear_clock.sbatch")
root=$base/analysis/g480_shear_clock_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
ref=provenance/results/g480_members_1758840
git -C "$repo" archive "$rev" provenance/tools "$ref" | tar -xf -
(cd "$ref"; sha256sum -c --status artifacts.sha256)
py=/home/kjhan/miniconda3/bin/python
args=("$ref/labels.npz")
sha256sum "$ref/labels.npz" > parents.sha256
dirs=(g480_series_1759522 g480_threshold_1759618)
if [[ ${2:-} == paired ]]; then dirs+=(g480_series_1759575); else test "$#" -eq 1; fi
for dir in "${dirs[@]}"; do
    p=$base/runs/$dir
    grep -Fxq G480_FORCE_SERIES "$p/COMPLETE"
    (cd "$p"; sha256sum -c --status artifacts.sha256 inputs.sha256 series.sha256)
    args+=("$p")
    sha256sum "$p/series.sha256" "$p/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/g480_shear_clock.py "${args[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 omissions.csv comparison.csv > artifacts.sha256
echo G480_SHEAR_CLOCK_ONLY > COMPLETE
