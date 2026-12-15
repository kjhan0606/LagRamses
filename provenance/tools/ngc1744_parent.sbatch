#!/bin/bash
#SBATCH --job-name=ngc1744-parent
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_parent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_parent_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_parent.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ngc1744_parent_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'NGC 1744 parent trace. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
tools=provenance/tools
mass=provenance/results/ngc1744_centres_1751479/products/budgets.csv
ledger=provenance/results/lcdm_photometric_zoom_1578501/parent_inputs.sha256
git -C "$repo" archive "$rev" "$tools" "$mass" "$ledger" | tar -xf -
cp "$ledger" parents.sha256
echo "0c105101c953d8e628fa57dae9305c95ec9fa41e7d628b32255dda4605724c23  $mass" >> parents.sha256
sha256sum -c --status parents.sha256
snap=/gpfs/kjhan/RAR_QUMOND/runs/lcdm_z0_parent_direct_1271100/output_00003/data_00003.h5
hop=$base/hop_lcdm_z0_1271118
so=$base/lcdm_z0_so_m200_1271672
map=$base/dmo_lagrangian_id_1269366
mkdir products
cd products
tools=../provenance/tools
export MPLCONFIGDIR="$root/mpl"
run_python(){ srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH "$py" -B "$@"; }
run_python "$tools/ngc1744_parent.py" rank "../$mass" "$so" > ../summary.txt
run_python "$tools/lcdm_z0_candidate_lagrangian_trace.py" "$snap" "$hop/catalog.csv" "$hop/groups.tag" "$hop/converted/id_by_row.npy" "$so/candidate_m200c.csv" "$so/summary.json" "$map/cell_xyz_by_id.npy" "$map/audit.json" "$PWD" --shared-anchor rank.csv NGC1744 > ../trace.log
run_python "$tools/lcdm_z0_center_sensitivity.py" "$snap" "$hop/catalog.csv" "$hop/groups.tag" "$so/candidate_m200c.csv" summary.json "$PWD" > ../centers.log
run_python "$tools/lcdm_photometric_zoom_points.py" "$PWD"
run_python "$tools/ngc1744_parent.py" count "$snap" >> ../summary.txt
cd "$root"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1744_PARENT_COMPLETE > COMPLETE
