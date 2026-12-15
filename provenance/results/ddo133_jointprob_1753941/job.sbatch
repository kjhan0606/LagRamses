#!/bin/bash
#SBATCH --job-name=rar-d13-jointprob
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_jointprob_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_jointprob_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_jointprob.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_jointprob_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_errors_1753697 provenance/results/ddo133_mixture_1753925 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
job=${2:?Pass the refine array ID}
checkdir() {
    local d="$1"
    grep -Fxq "$2" "$d/COMPLETE"
    grep -Fxq "$3" "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
}
for i in {0..3}; do
    checkdir "$base/ddo133_tilt_1753736_$i" DDO133_TILT_COMPLETE ddc74edefff223b8ec62fa02f2a1f1a004fb1506
    checkdir "$base/ddo133_velocity_1753559_$i" DDO133_VELOCITY_COMPLETE 12aed96dd898993e2bcabf50dc67809e4250ff43
done
if [[ "$job" != 0 ]]; then
checkdir "$base/ddo133_mixture_1753928" DDO133_MIXTURE_COMPLETE 9f81e09425108bcf21ee11d6be45bafe779f5b8d
checkdir "$base/ddo133_tiltgrid_1753775" DDO133_TILTGRID_COMPLETE b4269501647c36a36a05ffbb4980327359025477
for i in {0..15}; do
    checkdir "$base/ddo133_refine_${job}_$i" DDO133_REFINE_COMPLETE 1c682402614871692b731796c1149e0fa8f72ed7
done
fi
for ref in provenance/results/ddo133_errors_1753697 provenance/results/ddo133_mixture_1753925; do
    (cd "$ref"; sha256sum -c --status artifacts.sha256)
    sha256sum "$ref/artifacts.sha256" >> parents.sha256
done

srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_jointprob.py "$base" "$job" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_JOINTPROB_COMPLETE > COMPLETE
