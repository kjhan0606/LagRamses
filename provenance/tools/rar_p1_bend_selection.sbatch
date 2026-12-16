#!/bin/bash
#SBATCH --job-name=rar-p1-bend-selection
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_bend_selection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_bend_selection_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the full analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_bend_selection.sbatch")
out=$base/analysis/rar_p1_bend_selection_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
inputs=(provenance/results/{rar_ring_projection_1759026/rings.json,rar_p1_stellar_1760923/compiled_resolution_radii.csv,ngc7793_rotation_provenance_20261202/summary.json,ngc7793_bend_data_1749720/bends.json,ddo154_force_grid_1749741/profile.json,ddo154_force_grid_1749719/bends.json,ddo154_littlethings_inputs_20261202/cb1989_table6.csv})
git -C "$repo" archive "$rev" -- provenance/tools "${inputs[@]}" | tar -xf -
sha256sum job.sbatch revision.txt provenance/tools/rar_p1_bend_selection.py "${inputs[@]}" > inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH -u PYTHONHOME /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/rar_p1_bend_selection.py
sha256sum --strict --status -c inputs.sha256
sha256sum results.json inputs.sha256 > artifacts.sha256
printf '%s\n' VERIFIED > COMPLETE
