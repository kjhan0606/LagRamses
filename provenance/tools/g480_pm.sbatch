#!/bin/bash
#SBATCH --job-name=rar-g480-pm
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_pm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_pm_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_pm.sbatch")
root=$base/analysis/g480_pm_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
ref=provenance/results
items=(ngc1744_centres_1751479/budgets ngc1744_parent_1758264/mass)
shot=$ref/g480_shot_1760415
files=(provenance/tools "$shot/noise.csv" "$shot/artifacts.sha256")
for item in "${items[@]}"; do
    dir=$ref/${item%/*}
    files+=("$dir/artifacts.sha256" "$dir/products/${item#*/}.csv")
done
git -C "$repo" archive "$rev" "${files[@]}" | tar -xf -
for item in "${items[@]}"; do
    dir=$ref/${item%/*}
    file=products/${item#*/}.csv
    awk -v f="$file" -v d="$dir/" '$2==f {print $1"  "d f}' "$dir/artifacts.sha256" >> parents.sha256
done
awk -v d="$shot/" '$2=="noise.csv" {print $1"  "d $2}' "$shot/artifacts.sha256" >> parents.sha256
test "$(wc -l < parents.sha256)" -eq 3
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_pm.py > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 rays.csv changes.csv bends.csv summary.txt > artifacts.sha256
echo G480_PM_ONLY > COMPLETE
