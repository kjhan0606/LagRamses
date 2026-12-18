#!/bin/bash
#SBATCH --job-name=rar-l13-curve
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_curvature_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_curvature_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_curvature.sbatch")
out=$base/analysis/peak_pilot_curvature_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_pilot_l13_1775518" zoom
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
src=$base/analysis/peak_pilot_scales_1775708
(cd "$src";grep -Fxq PILOT_SCALES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd zoom;grep -Fxq PAIRED_L13_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
cp "$src/scales.csv" .
for name in peak_pilot_curvature qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py scales.csv zoom/{summary.json,products.sha256} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_pilot_curvature.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch curvature.csv > artifacts.sha256
echo PILOT_CURVATURE_VERIFIED > COMPLETE
