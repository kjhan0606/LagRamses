#!/bin/bash
#SBATCH --job-name=rar-d13-tilt
#SBATCH --array=0-3%4
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_tilt_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_tilt_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_tilt.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_tilt_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_public_inputs provenance/results/ddo133_light_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
pub=provenance/results/ddo133_public_inputs
light=provenance/results/ddo133_light_inputs
cmp "$light/catalog_sky.csv" "$data/s4g/catalog_sky.csv"
cat "$pub/s4g.sha256" "$light/catalogue.sha256" | sed "s|  |  $data/s4g/|" > parents.sha256
head -2 "$pub/maps.sha256" | sed "s|  |  $data/|" >> parents.sha256
p=provenance/results/ddo133_light_1753075
(cd "$p"; sha256sum -c --status artifacts.sha256)
sha256sum "$p/artifacts.sha256" provenance/results/ddo133_baryons_1674140/ddo133_{maps.json,stellar_annuli.csv} >> parents.sha256
sha256sum -c --status parents.sha256
job=${2:?Velocity array ID}
d=$base/ddo133_velocity_${job}_$SLURM_ARRAY_TASK_ID
grep -Fxq DDO133_VELOCITY_COMPLETE "$d/COMPLETE"
grep -Fxq 12aed96dd898993e2bcabf50dc67809e4250ff43 "$d/revision.txt"
(cd "$d"; sha256sum -c --status artifacts.sha256)
sha256sum "$d/artifacts.sha256" >> parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_tilt.py "$data" "$base" "$job" products "$SLURM_ARRAY_TASK_ID"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_TILT_COMPLETE > COMPLETE
