#!/bin/bash
#SBATCH --job-name=rar-l14-cover
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_coverage_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_coverage.sbatch")
case "$mode" in
    control) run=$base/runs/lcdm_g434_fullphysics_epoch_1767665; flag=LCDM_G434_FULLPHYSICS_MATCHED_EPOCH_VERIFIED ;;
    zoom) run=$base/runs/peak_zoom_lepoch_1776336; flag=LCDM_ZOOM_EPOCH_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_zoom_coverage_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Read one snapshot on L8. Tables only, no snapshots or backups." > output_policy.txt
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
ln -s "$run/output_00001/data_00001.h5" data.h5
log=run.log
if [[ $mode == zoom ]];then log=rank_0.log;fi
sed -n '/Initial mesh structure/,/Starting time integration/p' "$run/$log" > initial.txt
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/summary.json" > first.json
git -C "$repo" archive "$rev" provenance/tools/{peak_zoom_coverage,lcdm_g205_spatial_refinement_z49}.py | tar -xf -
sha256sum provenance/tools/*.py initial.txt target.json first.json "$run/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_coverage.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json > artifacts.sha256
echo CDM_COVERAGE_MEASURED > COMPLETE
