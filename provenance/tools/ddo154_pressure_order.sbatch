#!/bin/bash
#SBATCH --job-name=rar-ddo154-pressure-order
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_order_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_order_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?analysis revision}
physics_rev=cb6b069ae91334a07d9fdedcb670e9ae853b2b71
runner=provenance/tools/ddo154_pressure_order.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
nfw=$base/analysis/ddo154_hydrostatic_1766934_0
qumond=$base/analysis/ddo154_hydrostatic_1766934_1
for path in "$nfw" "$qumond"; do
    (cd "$path"; grep -Fxq DDO154_HYDROSTATIC_VERIFIED COMPLETE; grep -Fxq "$physics_rev" revision.txt; sha256sum -c --status artifacts.sha256 inputs.sha256)
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
root=$base/analysis/ddo154_pressure_order_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$physics_rev" > physics_revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/ddo154_pressure_order.py" > pressure_order.py
git -C "$repo" archive "$physics_rev" provenance/tools/{ngc2403_fr02_periodic_boxes,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar -xf -
printf '%s\n' "Development-only finite-window pressure order on existing 256-cubed equilibrium octants. No new observed velocities, snapshots or backups. Free bytes=$free; budget 256 MiB." > output_policy.txt
sha256sum job.sbatch revision.txt physics_revision.txt pressure_order.py provenance/tools/*.py output_policy.txt "$nfw/artifacts.sha256" "$qumond/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH PYTHONPATH="$root/provenance/tools" /home/kjhan/miniconda3/bin/python -sB pressure_order.py "$nfw" "$qumond" --workers "$SLURM_CPUS_PER_TASK" > report.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 report.json > artifacts.sha256
echo DDO154_PRESSURE_ORDER_DEVELOPMENT_MEASURED > COMPLETE
