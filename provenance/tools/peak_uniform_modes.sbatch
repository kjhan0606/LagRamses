#!/bin/bash
#SBATCH --job-name=rar-uniform-modes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=9G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_uniform_modes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_uniform_modes_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_uniform_modes_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_uniform_modes.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
parent=$base/initial_conditions/peak_parent_music_1772889
(cd "$parent";grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for d in q l;do mkdir "$d";ln -s "$parent/$d/ics/level_008" "$d/ic8";done
for p in peak_seed_modes peak_zoom_curl qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra peak_gas_window peak_aperture peak_force_kernel lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
for pair in peak_lcdm_components_1778969/summary.json:lcdm.json;do
    git -C "$repo" show "$1:provenance/results/${pair%:*}" > "${pair#*:}"
done
prior=$base/analysis/peak_seed_velocity_1779313
(cd "$prior";grep -Fxq SEED_VELOCITY_COMPARED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$prior/vectors.npz" reference.npz
sha256sum *.py target.json lcdm.json reference.npz {q,l}/ic8/ic_velb{x,y,z} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_seed_modes.py uniform > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json projections.npz > artifacts.sha256
echo UNIFORM_MODES_VERIFIED > COMPLETE
