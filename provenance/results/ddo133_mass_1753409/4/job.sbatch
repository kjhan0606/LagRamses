#!/bin/bash
#SBATCH --job-name=rar-d13-mass
#SBATCH --array=0-11%4
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=30G
#SBATCH --time=00:24:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_mass_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_mass_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_mass.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_mass_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_maps_1753106 provenance/results/ddo133_field_1753130 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
dir=provenance/results/ddo133_maps_1753106
grep -Fxq DDO133_MAPS_COMPLETE "$dir/COMPLETE"
(cd "$dir"; sha256sum -c --status artifacts.sha256)
sha256sum "$dir/artifacts.sha256" > parents.sha256
b=provenance/results/ddo133_field_1753130/$((SLURM_ARRAY_TASK_ID % 4))
grep -Fxq DDO133_FIELD_COMPLETE "$b/COMPLETE"
(cd "$b"; sha256sum -c --status artifacts.sha256)
sha256sum "$b/artifacts.sha256" >> parents.sha256
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_ddo133_mass.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_mass.py provenance/results products "$SLURM_ARRAY_TASK_ID"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_MASS_COMPLETE > COMPLETE
