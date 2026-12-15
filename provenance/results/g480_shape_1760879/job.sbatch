#!/bin/bash
#SBATCH --job-name=rar-g480-shape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_shape.sbatch")
low=$base/initial_conditions/dmo_g480_l11_1758457
high=$base/initial_conditions/dmo_g480_l12_1758504
members=$base/analysis/g480_members_1758840
root=$base/analysis/g480_shape_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
git -C "$repo" archive "$rev" provenance/tools provenance/results/g480_members_1758840 | tar -xf -
cmp "$members/artifacts.sha256" provenance/results/g480_members_1758840/artifacts.sha256
grep -Fxq G480_MEMBERS_ONLY "$members/COMPLETE"
(cd "$members"; sha256sum -c --status artifacts.sha256)
sha256sum "$members/labels.npz" > parents.sha256
for level in 11 12; do
    dir=$low
    if [[ $level == 12 ]]; then dir=$high; fi
    grep -Fxq G480_DMO_IC_VERIFIED "$dir/COMPLETE"
    awk -v root="$dir/" -v lev="$level" '$2 ~ /^(audit.json|points.txt|pair.json)$/ || $2 ~ ("^ics/level_0" lev "/ic_(refmap|posc[xyz]|velc[xyz]|deltab)$") {print $1"  "root $2}' "$dir/inputs.sha256" "$dir/artifacts.sha256" >> parents.sha256
done
test "$(wc -l < parents.sha256)" -eq 22
for p in "$base/runs/g480_force_l11_1759063" "$base/runs/g480_force_l12_1759091"; do
    grep -Fxq G480_INITIAL_FORCE_ONLY "$p/COMPLETE"
    (cd "$p"; sha256sum -c --status artifacts.sha256)
    sha256sum "$p/forces.bin" >> parents.sha256
done
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_shape.py "$base" "$members/labels.npz"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 shape.csv > artifacts.sha256
echo G480_SHAPE_ONLY > COMPLETE
