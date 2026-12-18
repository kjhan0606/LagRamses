#!/bin/bash
#SBATCH --job-name=rar-mass-depth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_depth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mass_depth_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mass_depth.sbatch")
out=$base/analysis/peak_mass_depth_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_pilot_l13_1775518" wide
ln -s "$base/initial_conditions/peak_pilot_l14_1775743" compact
for d in wide compact;do
    level=13
    if [[ $d == compact ]];then level=14;fi
    (cd "$d";grep -Fxq "PAIRED_L${level}_MEASURED" COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
done
for name in peak_mass_depth peak_mass_weights qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for path in peak_zoom_sparc_1775022/budget.tsv peak_mass_transfer_1775751/mass.csv peak_mass_aperture_1775764/apertures.csv;do
    git -C "$repo" show "$rev:provenance/results/$path" > "${path##*/}"
    git -C "$repo" show "$rev:provenance/results/${path%/*}/artifacts.sha256" | awk -v file="${path##*/}" '$2==file' | sha256sum --strict -c -
done
sha256sum *.py *.csv budget.tsv {wide,compact}/{summary.json,products.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_mass_depth.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch depth.tsv > artifacts.sha256
echo DEPTH_APERTURES_VERIFIED > COMPLETE
