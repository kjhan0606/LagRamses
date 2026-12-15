#!/bin/bash
#SBATCH --job-name=rar-ring-proj
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_ring_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_ring_projection_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_ring_projection.sbatch")
out=$base/analysis/rar_ring_projection_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_ring_{projection,inputs}.py \
    provenance/results/{ngc7793_bend_data_1749720,ddo154_force_grid_1749719}/same_halo.csv \
    provenance/results/rar_pilot_curvature_1758956/{profile,curvature}.json \
    provenance/results/ddo154_force_grid_1749741/profile.json \
    provenance/results/{ngc7793,ddo154}_photometric_halo_20261203/summary.json |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH LD_LIBRARY_PATH
PY=/home/kjhan/miniconda3/bin/python
"$PY" -Bs provenance/tools/rar_ring_inputs.py --prepare
"$PY" -Bs provenance/tools/rar_ring_projection.py
"$PY" -Bs provenance/tools/rar_ring_inputs.py --check
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch rings.json distances.json summary.json pilot_rar.pdf > artifacts.sha256
echo PROJECTION_CHECKED > COMPLETE
