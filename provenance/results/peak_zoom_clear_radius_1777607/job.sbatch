#!/bin/bash
#SBATCH --job-name=rar-l14-radius
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_clear_radius_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_clear_radius_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_clear_radius.sbatch")
case "$mode" in
    test) run=none ;;
    early) run=$base/runs/peak_zoom_lepoch_1776871; flag=LCDM_ZOOM_EARLY_VERIFIED ;;
    zoom) run=$base/runs/peak_zoom_lepoch_1776336; flag=LCDM_ZOOM_EPOCH_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_zoom_clear_radius_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Geometric coverage test or read one existing snapshot. No new snapshots or backups." > output_policy.txt
if [[ $mode != test ]];then
    (cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    ln -s "$run" run
fi
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/summary.json" > first.json
git -C "$repo" archive "$rev" provenance/tools/{peak_zoom_clear_radius,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49}.py | tar -xf -
sha256sum provenance/tools/*.py target.json first.json > inputs.sha256
if [[ $mode != test ]];then sha256sum "$run/artifacts.sha256" >> inputs.sha256;fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_clear_radius.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json > artifacts.sha256
echo LCDM_CLEARANCE_MEASURED > COMPLETE
