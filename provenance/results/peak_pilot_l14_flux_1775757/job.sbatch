#!/bin/bash
#SBATCH --job-name=rar-L13-flux
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_l13_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_l13_flux_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ "$2" =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_l13_flux.sbatch")
level=${3:-13}
case $level in
    13) prior=peak_pilot_flux_1775380;;
    14) prior=peak_pilot_l13_flux_1775524; test "$2" = 1775743;;
    *) exit 2;;
esac
out=$base/analysis/peak_pilot_l${level}_flux_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
ln -s "$base/initial_conditions/peak_pilot_l${level}_$2" zoom
(cd zoom;grep -Fxq "PAIRED_L${level}_MEASURED" COMPLETE;sha256sum --strict --status -c inputs.sha256 products.sha256 artifacts.sha256)
(cd zoom/parent;sha256sum --strict --status -c artifacts.sha256)
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in peak_pilot_flux qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_zoom_apertures_1774990/apertures.tsv" > apertures.tsv
git -C "$repo" show "$rev:provenance/results/$prior/summary.json" > prior.json
sha256sum prior.json *.py apertures.tsv zoom/{summary.json,products.sha256,artifacts.sha256} zoom/parent/artifacts.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B peak_pilot_flux.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo INITIAL_FLUX_MEASURED > COMPLETE
