#!/bin/bash
#SBATCH --job-name=rar-g480-recover
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_recover_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_recover_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_recover.sbatch")
root=$base/analysis/g480_recover_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
ref=provenance/results
shot=$ref/ngc1744_centres_1751479
a=$base/analysis
p=$a/g480_asym_1760528
grep -Fxq G480_ASYM_ONLY "$p/COMPLETE"
(cd "$p"; sha256sum -c --status artifacts.sha256 parents.sha256)
git -C "$repo" archive "$rev" provenance/tools "$shot/products/budgets.csv" "$shot/artifacts.sha256" "$ref/ngc1744_centre_grids_1751504/artifacts.sha256" "$ref/ngc1744_sky_1751511/artifacts.sha256" | tar -xf -
(cd "$shot"; sha256sum -c --status --ignore-missing artifacts.sha256)
sha256sum "$p/fits.csv" "$p/profiles.csv" "$shot/products/budgets.csv" > parents.sha256
for item in ngc1744_centre_grids_1751504 ngc1744_sky_1751511; do
    awk -v d="$a/$item/" '$2 ~ /\/[AC]\/fields\/fields.npz$/ {print $1"  "d $2}' "$ref/$item/artifacts.sha256" >> parents.sha256
done
test "$(wc -l < parents.sha256)" -eq 19
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_recover.py "$a" "$p" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 *.csv summary.txt > artifacts.sha256
echo G480_RECOVER_ONLY > COMPLETE
