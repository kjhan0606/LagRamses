#!/bin/bash
#SBATCH --job-name=rar-ngc2403-gap
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_excess_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_excess_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_excess.sbatch")
root=$base/analysis/ngc2403_excess_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir revision
git -C "$repo" archive "$revision" \
    provenance/tools/{ngc2403_excess,rar_zoom_spherical,rar_pilot_equal_gbar,ngc2403_radial_contrast,sparc_baryon_feature_screen}.py provenance/results/ngc2403_external_halo_1324385/rings.csv | tar -x -C revision
output=excess.json
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/ngc2403_excess.py
sha256sum "$output" revision.txt job.sbatch > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC2403_EXCESS_COMPLETE\n' > COMPLETE
