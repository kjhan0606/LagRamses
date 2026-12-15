#!/bin/bash
#SBATCH --job-name=ngc1744-regions
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_regions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_regions_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_regions.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_regions_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 L12 geometry forecast only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
tools=provenance/tools
ref=provenance/results
old=$base/ngc1744_parent_1758264
git -C "$repo" archive "$rev" "$tools" "$ref/ddo47_buffer_1756732/products/region_4_4.ini" "$ref/g1059_phase_1756836/products/lcdm_g1059_ic_1756774.txt" "$ref/ngc1744_parent_1758264/artifacts.sha256" | tar -xf -
cmp "$ref/ngc1744_parent_1758264/artifacts.sha256" "$old/artifacts.sha256"
(cd "$old"; grep -Fxq NGC1744_PARENT_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256; sha256sum -c --status parents.sha256)
sha256sum "$old/artifacts.sha256" "$old/parents.sha256" > parents.sha256
snap=/gpfs/kjhan/RAR_QUMOND/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
ids=$base/hop_lcdm_z0_1271118/converted/id_by_row.npy
map=$base/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
mkdir products
export MPLCONFIGDIR="$root/mpl"
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH "$py" -B "$tools/ngc1744_regions.py" "$snap" "$ids" "$map" "$old/products" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_REGIONS_COMPLETE > COMPLETE
