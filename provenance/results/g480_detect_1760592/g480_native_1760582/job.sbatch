#!/bin/bash
#SBATCH --job-name=rar-g480-native
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_native_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_native_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_native.sbatch")
root=$base/analysis/g480_native_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
a=$base/analysis
ref=provenance/results
beam=$ref/ngc1744_hi_1737671/measured/summary.json
fit=$ref/g480_asym_1760528/g480_asym_1760528
git -C "$repo" archive "$rev" provenance/tools "$beam" "$fit" "$ref/ngc1744_centre_grids_1751504/artifacts.sha256" "$ref/ngc1744_disc_1751472/artifacts.sha256" | tar -xf -
(cd "$fit"; sha256sum -c --status artifacts.sha256)
sha256sum "$beam" "$fit/profiles.csv" "$fit/fits.csv" > parents.sha256
item=ngc1744_centre_grids_1751504
awk -v d="$a/$item/" '$2 ~ /^products\/fine\/[AC]\/(fields\/(report.json|planes.npz)|source\/sources.json)$/ {print $1"  "d $2}' "$ref/$item/artifacts.sha256" >> parents.sha256
item=ngc1744_disc_1751472
awk -v d="$a/$item/" '$2=="measured/r00_t00.npz" || $2=="measured/r10_t00.npz" {print $1"  "d $2}' "$ref/$item/artifacts.sha256" >> parents.sha256
prior=$a/g480_gas_1760554
(cd "$prior"; sha256sum -c --status artifacts.sha256)
sha256sum "$prior/checks.csv" "$prior/responses.csv" >> parents.sha256
test "$(wc -l < parents.sha256)" -eq 13
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_native.py "$a" "$beam" "$prior" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 models.npz checks.csv responses.csv summary.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G480_NATIVE_ONLY > COMPLETE
