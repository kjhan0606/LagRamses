#!/bin/bash
#SBATCH --job-name=rar-fr02-zgrid
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_vertical_grids_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_vertical_grids_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_vertical_grids.sbatch")
parent_id=${2:?Pass the completed vertical sampling job ID}
[[ "$parent_id" =~ ^[0-9]+$ ]]
parent=$base/analysis/ngc2403_vertical_$parent_id
test ! -e "$parent/FAILED"
grep -Fxq NGC2403_VERTICAL_COMPLETE "$parent/COMPLETE"
test "$(cat "$parent/revision.txt")" = "$revision"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/ngc2403_vertical_grids_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf "%s\n" "static analysis only, zero snapshots and backups" "free_bytes=$free" "reserve_bytes=268435456" > output_policy.txt
mkdir revision
printf '%s\n' "$parent_id" > parent_job.txt
mkdir compiled
cp "$parent"/{vertical.json,artifacts.sha256,revision.txt,job.sbatch,output_policy.txt} compiled/
(cd compiled && sha256sum -c --status artifacts.sha256)
grep -Eq '^[0-9a-f]{64}  vertical.json$' compiled/artifacts.sha256
test "$(cat compiled/revision.txt)" = "$revision"
cmp compiled/job.sbatch <(git -C "$repo" show "$revision:provenance/tools/ngc2403_vertical.sbatch")
git -C "$repo" archive "$revision" \
    provenance/tools/{ngc2403_vertical_grids,ngc2403_lagr_rar,rar_zoom_spherical,ngc2403_vertical,ngc2403_fr02_periodic_boxes}.py \
    provenance/tools/{ngc2403_frozen_bends,ngc2403_cpu512_radial_holdout,ngc2403_gap_scan,ngc2403_external_halo,ngc2403_radial_contrast}.py \
    provenance/tools/{rar_zoom_equal_gbar,rar_zoom_matched_rar,rar_zoom_force_convergence}.py \
    provenance/results/ngc2403_external_halo_1324385/halo.csv \
    provenance/results/ngc2403_ml_newton_1284238/{comparison.csv,summary.json} \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} | tar -x -C revision
sha256sum compiled/* parent_job.txt revision/provenance/tools/*.py revision/provenance/results/*/*.* revision/provenance/results/*/gate512/* > inputs.sha256
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/ngc2403_vertical_grids.py "$SLURM_CPUS_PER_TASK"
sha256sum -c --status inputs.sha256
sha256sum grids_ml{05,07}.json inputs.sha256 revision.txt job.sbatch output_policy.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC2403_VERTICAL_GRIDS_COMPLETE\n' > COMPLETE
