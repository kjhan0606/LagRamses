#!/bin/bash
#SBATCH --job-name=ddo168-dense
#SBATCH --partition=normal
#SBATCH --array=0-2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_dense_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_dense_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_dense.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_dense_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. DDO 168 development case. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/sparc_pair_inputs | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=/home/kjhan/BackUP/rar/data/rar_pair_168_300
sed -n "/DDO168\|UGC08320/s|  |  $data/|p" provenance/results/sparc_pair_inputs/maps.sha256 > parents.sha256
light=$base/ddo168_light_1755630/products/summary.csv
echo "$(git -C "$repo" show "$rev:provenance/results/ddo168_light_1755630/products/summary.csv" | sha256sum | cut -c1-64)  $light" >> parents.sha256
sha256sum -c --status parents.sha256
ids=(3 5 7)
parent=$base/ddo168_inclinations_1756144_${ids[$SLURM_ARRAY_TASK_ID]}
(cd "$parent";test -s COMPLETE;sha256sum -c --status artifacts.sha256)
sha256sum "$parent/products/profiles.csv" >> parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_dense.py "$data" "$light" products "$parent/products/profiles.csv"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_DENSE_COMPLETE > COMPLETE
