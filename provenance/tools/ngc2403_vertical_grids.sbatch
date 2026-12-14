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
root=$base/analysis/ngc2403_vertical_grids_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir revision
git -C "$repo" archive "$revision" \
    provenance/tools/{ngc2403_vertical_grids,ngc2403_lagr_rar,rar_zoom_spherical,ngc2403_vertical,ngc2403_fr02_periodic_boxes}.py \
    provenance/results/ngc2403_ml_newton_1284238/{comparison.csv,summary.json} \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} | tar -x -C revision
sha256sum revision/provenance/tools/*.py revision/provenance/results/*/*.* revision/provenance/results/*/gate512/* > inputs.sha256
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$root/mpl-cache"
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    revision/provenance/tools/ngc2403_vertical_grids.py "$SLURM_CPUS_PER_TASK"
sha256sum -c --status inputs.sha256
sha256sum grids_ml{05,07}.json inputs.sha256 revision.txt job.sbatch > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'NGC2403_VERTICAL_GRIDS_COMPLETE\n' > COMPLETE
