#!/bin/bash
#SBATCH --job-name=rar-d13-covariance
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_covariance_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_covariance_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_covariance.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_covariance_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 provenance/results/ddo133_contrast_1753646 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
pub=provenance/results/ddo133_public_inputs
sed -n "2s|  |  $data/|p" "$pub/maps.sha256" > parents.sha256
sha256sum provenance/results/ddo133_baryons_1674140/ddo133_maps.json provenance/results/ddo133_light_1753075/products/geometry.json >> parents.sha256
sha256sum -c --status parents.sha256
ref=provenance/results/ddo133_contrast_1753646
(cd "$ref"; sha256sum -c --status artifacts.sha256)
sha256sum "$ref/artifacts.sha256" >> parents.sha256
job=${2:?Pass the velocity array ID}
for i in {0..3}; do
    d=$base/ddo133_velocity_${job}_$i
    grep -Fxq DDO133_VELOCITY_COMPLETE "$d/COMPLETE"
    grep -Fxq 12aed96dd898993e2bcabf50dc67809e4250ff43 "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_ddo133_covariance.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_covariance.py "$base" "$job" "$data" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_COVARIANCE_COMPLETE > COMPLETE
