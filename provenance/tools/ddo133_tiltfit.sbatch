#!/bin/bash
#SBATCH --job-name=rar-d13-tiltfit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_tiltfit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_tiltfit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_tiltfit.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_tiltfit_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_errors_1753697 provenance/results/ddo133_scale_1753716 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
job=${2:?Pass the tilt array ID}
for i in {0..3}; do
    d=$base/ddo133_tilt_${job}_$i
    grep -Fxq DDO133_TILT_COMPLETE "$d/COMPLETE"
    grep -Fxq ddc74edefff223b8ec62fa02f2a1f1a004fb1506 "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
for ref in provenance/results/ddo133_errors_1753697 provenance/results/ddo133_scale_1753716; do
    (cd "$ref"; sha256sum -c --status artifacts.sha256)
    sha256sum "$ref/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_tiltfit.py "$base" "$job" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_TILTFIT_COMPLETE > COMPLETE
