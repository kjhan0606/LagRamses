#!/bin/bash
#SBATCH --job-name=ddo47-buffer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_buffer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_buffer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo47_buffer.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo47_buffer_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Read-only parent particle tracing. No measured speed values, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
git -C "$repo" show "$rev:provenance/results/lcdm_photometric_zoom_1578501/parent_inputs.sha256" > parents.sha256
rank=$base/ddo47_parent_1756650/products/shortlist.csv
cmp "$rank" <(git -C "$repo" show "$rev:provenance/results/ddo47_parent_1756650/products/shortlist.csv")
sha256sum "$rank" >> parents.sha256
sha256sum -c --status parents.sha256
snap=$base/../runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
hop=$base/hop_lcdm_z0_1271118
so=$base/lcdm_z0_so_m200_1271672
map=$base/dmo_lagrangian_id_1269366
mkdir products
src=$base/ddo47_trace_1756700
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/ddo47_trace_1756700/artifacts.sha256")
(cd "$src";sha256sum -c --status artifacts.sha256)
sha256sum "$src"/products/{center_sensitivity.json,candidate_traces.npz} >> parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo47_buffer.py "$snap" "$hop/groups.tag" "$map/cell_xyz_by_id.npy" "$src/products" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO47_BUFFER_COMPLETE > COMPLETE
