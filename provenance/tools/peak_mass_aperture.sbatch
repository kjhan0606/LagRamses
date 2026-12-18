#!/bin/bash
#SBATCH --job-name=rar-mass-ap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_aperture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_aperture_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mass_aperture.sbatch")
out=$base/analysis/peak_mass_aperture_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_pilot_l13_1775518" zoom
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
src=$base/analysis/peak_mass_transfer_1775751
(cd "$src";grep -Fxq MASS_TRANSFER_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd zoom;grep -Fxq PAIRED_L13_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
cp "$src/mass.csv" .
for name in peak_mass_aperture peak_mass_weights qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py mass.csv zoom/{summary.json,products.sha256} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_mass_aperture.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch apertures.csv > artifacts.sha256
echo MASS_APERTURE_VERIFIED > COMPLETE
