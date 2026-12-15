#!/bin/bash
#SBATCH --job-name=ddo168-inc
#SBATCH --partition=normal
#SBATCH --array=0-7%4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_inclinations_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_inclinations_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_inclinations.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_inclinations_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. DDO 168 development case. SPARC velocities included. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/sparc_pair_inputs provenance/results/ddo168_field_1755705/products/curves.csv provenance/results/ddo168_refine_1755712/products/curves.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=/home/kjhan/BackUP/rar/data/rar_pair_168_300
sed -n "/DDO168\|UGC08320/s|  |  $data/|p" provenance/results/sparc_pair_inputs/maps.sha256 > parents.sha256
light=$base/ddo168_light_1755630/products/summary.csv
echo "$(git -C "$repo" show "$rev:provenance/results/ddo168_light_1755630/products/summary.csv" | sha256sum | cut -c1-64)  $light" >> parents.sha256
sha256sum -c --status parents.sha256
sha256sum provenance/results/*/products/curves.csv >> parents.sha256
sparc=/home/kjhan/BackUP/rar/data/sparc
echo "9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c  $sparc/MassModels_Lelli2016c.mrt" >> parents.sha256
echo "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243  $sparc/SPARC_Lelli2016c.mrt" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_inclinations.py "$data" "$light" products "$sparc" "$SLURM_ARRAY_TASK_ID"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_INCLINATIONS_COMPLETE > COMPLETE
