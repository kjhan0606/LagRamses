#!/bin/bash
#SBATCH --job-name=rar-pilot-xfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_transfer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_pilot_transfer.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/rar_pilot_transfer_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. Archived fixed fields. No new speed data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/rar_pilot_mesh_1753368 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
parent=$base/rar_pilot_mesh_1753368
cmp "$parent/results.sha256" provenance/results/rar_pilot_mesh_1753368/results.sha256
(cd "$parent"; grep -Fxq COMPLETE COMPLETE; sha256sum -c --status results.sha256; sha256sum -c --status inputs.sha256)
sha256sum "$parent"/{mesh_0.5.json,mesh_0.7.json,halo.csv,halo.json,bends.json,ring_fields.json,summary.json,terms.csv} > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/rar_pilot_transfer.py "$parent" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo RAR_PILOT_TRANSFER_COMPLETE > COMPLETE
