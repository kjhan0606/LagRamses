#!/bin/bash
#SBATCH --job-name=rar-seed-proj
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_force_modes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_force_modes_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_seed_force_modes_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_force_modes.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_dual_series_1776625" q
ln -s "$base/runs/peak_zoom_lepoch_1776871" l
ln -s "$base/initial_conditions/peak_pilot_l14_1775743" zoom
for f in peak_seed_force_audit peak_seed_force_modes qumond_parent_spectra lcdm_g434_music_replay; do
    git -C "$repo" show "$1:provenance/tools/$f.py" > "$f.py"
done
src=provenance/results/peak_seed_force_audit_1780958
git -C "$repo" show "$1:$src/summary.json" > reference.json
git -C "$repo" show "$1:$src/inputs.sha256" | grep '  [ql]/ic14/ic_deltab$' > inputs.sha256
src=provenance/results/peak_pilot_l14_1775743
git -C "$repo" show "$1:$src/summary.json" > target.json
git -C "$repo" show "$1:$src/inputs.sha256" | grep -E '  (parent/wnoise_0008.bin|[ql]/(transfer_z99.dat|work/music.conf))$' |sed 's@  @  zoom/@' >> inputs.sha256
test "$(wc -l < inputs.sha256)" = 7
sha256sum *.py *.json >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_seed_force_modes.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo SEED_FORCE_MODES_VERIFIED > COMPLETE
