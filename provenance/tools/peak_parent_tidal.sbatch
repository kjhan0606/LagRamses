#!/bin/bash
#SBATCH --job-name=rar-tidal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_tidal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_tidal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_parent_tidal_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_parent_tidal.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_parent_tidal peak_uniform_force qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/pilot.tsv" > pilot.tsv
ln -s "$base/initial_conditions/peak_parent_music_1772889/q/ics/level_008/ic_deltab" ic_deltab
echo "3a36a13caad0964349a50719e7f5877afaae519afdf11d0b078d4878aca941f8  ic_deltab" | sha256sum --strict -c -
sha256sum *.py pilot.tsv ic_deltab > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_parent_tidal.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch pilot.tsv sites.tsv summary.json > artifacts.sha256
echo INITIAL_TIDAL_VERIFIED > COMPLETE
