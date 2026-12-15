#!/bin/bash
#SBATCH --job-name=rar-g480-scale
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_scale_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_scale_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_scale.sbatch")
root=$base/analysis/g480_scale_${SLURM_JOB_ID:?}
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
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/g480_scale.py --test
echo 'Analytic checks passed'
if [[ "$2" == --test ]]; then
    sha256sum revision.txt job.sbatch > artifacts.sha256
    echo G480_SCALE_ANALYTIC > COMPLETE
    exit 0
fi
shift
test "$#" -eq 1 || test "$#" -eq 2
level=11
args=("$ref/labels.npz")
sha256sum "$ref/labels.npz" > parents.sha256
for id in "$@"; do
    [[ "$id" =~ ^[0-9]+$ ]]
    p=$base/runs/g480_force_l${level}_$id
    grep -Fxq G480_INITIAL_FORCE_ONLY "$p/COMPLETE"
    (cd "$p"; sha256sum -c --status artifacts.sha256 inputs.sha256)
    args+=("$p/forces.bin")
    sha256sum "$p/forces.bin" "$p/artifacts.sha256" >> parents.sha256
    level=$((level+1))
done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/g480_scale.py "${args[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 vectors.csv shear.csv > artifacts.sha256
echo G480_SCALE_ONLY > COMPLETE
