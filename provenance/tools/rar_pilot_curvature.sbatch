#!/bin/bash
#SBATCH --job-name=rar-curvature
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_curvature_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_curvature_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/rar_pilot_curvature.sbatch")
root=$base/analysis/rar_pilot_curvature_${SLURM_JOB_ID:?}
shift
[[ $# == 0 || ( $# == 1 && $1 == --locations ) ]]
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 67108864
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir revision
git -C "$repo" archive "$revision" \
    provenance/tools/{ngc7793_bend_data,ngc7793_outer_holdout,ngc2403_bend_data,ngc2403_frozen_bends,ngc2403_cpu512_radial_holdout,ngc2403_gap_scan,ngc2403_external_halo,ngc2403_radial_contrast}.py \
    provenance/tools/{ngc2403_joint_shape,rar_continuous_halo,rar_shared_ring_box,rar_zoom_equal_gbar,rar_zoom_matched_rar,rar_zoom_force_convergence}.py \
    provenance/results/{ngc7793_photometric_halo_20261203,ngc7793_rotation_provenance_20261202}/summary.json | tar -x -C revision
git -C "$repo" archive "$revision" \
    provenance/tools/{rar_pilot_curvature,rar_bend_location}.py \
    provenance/results/{ddo154_force_grid_1749719,ngc7793_bend_data_1749720}/same_halo.csv \
    provenance/results/ddo154_force_grid_1749741/profile.json \
    provenance/results/ddo154_photometric_halo_20261203/summary.json | tar -x -C revision
outputs=(bends.json profile.json curvature.json)
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/rar_pilot_curvature.py "$@"
sha256sum "${outputs[@]}" revision.txt job.sbatch > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'RAR_CURVATURE_COMPLETE\n' > COMPLETE
