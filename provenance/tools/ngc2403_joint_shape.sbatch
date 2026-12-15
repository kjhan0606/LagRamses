#!/bin/bash
#SBATCH --job-name=rar-joint-shape
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_joint_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_joint_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
mode=${2:-matched}
case "$mode" in
    matched) output=joint_shape.csv; options=() ;;
    scan) output=local_scan.csv; options=(--local-scan) ;;
    family) output=family_separation.csv; options=(--family-separation) ;;
    *) echo "Unknown comparison mode: $mode" >&2; exit 2 ;;
esac
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_joint_shape.sbatch")
root=$base/analysis/ngc2403_joint_shape_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir revision
inputs=provenance/results/ngc2403_external_halo_1324385
git -C "$repo" archive "$revision" \
    "$inputs/rings.csv" "$inputs/halo.csv" "$inputs/results.sha256" \
    provenance/tools/{ngc2403_joint_shape,ngc2403_local_scan,ngc2403_radial_contrast,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py \
    | tar -x -C revision
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/ngc2403_joint_shape.py "$output" "${options[@]}"
sha256sum "$output" revision.txt job.sbatch > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'JOINT_SHAPE_COMPLETE\n' > COMPLETE
