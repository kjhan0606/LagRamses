#!/bin/bash
#SBATCH --job-name=rar-l13-moments
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_moments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_moments_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_moments.sbatch")
out=$base/analysis/peak_pilot_moments_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_pilot_l13_1775518" zoom
ln -s "$base/initial_conditions/peak_pilot_zoom_1775366" shallow
for key in zoom shallow;do
    num=1775524
    prefix=peak_pilot_l13_flux
    if [[ $key == shallow ]]; then num=1775380;prefix=peak_pilot_flux;fi
    src=$base/analysis/${prefix}_$num
    (cd "$src";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cp "$src/summary.json" "$key.json"
    (cd "$key";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
done
for name in peak_pilot_moments qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py *.json {zoom,shallow}/{summary.json,products.sha256} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_pilot_moments.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo PILOT_MOMENTS_VERIFIED > COMPLETE
