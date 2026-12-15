#!/bin/bash
#SBATCH --job-name=rar-xfer-press
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_transfer_pressure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_transfer_pressure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_transfer_pressure.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/rar_transfer_pressure_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. Archived Iorio circular speeds and pilot fields. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo154_force_grid_1749741/profile.json provenance/results/ddo154_pressure_projection_1753425/projection.csv provenance/results/rar_pilot_transfer_1755792/products/cases.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
sha256sum provenance/results/ddo154_force_grid_1749741/profile.json provenance/results/ddo154_pressure_projection_1753425/projection.csv provenance/results/rar_pilot_transfer_1755792/products/cases.csv > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/rar_transfer_pressure.py provenance/results products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo RAR_TRANSFER_PRESSURE_COMPLETE > COMPLETE
