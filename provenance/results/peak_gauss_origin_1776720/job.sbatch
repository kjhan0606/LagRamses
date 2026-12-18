#!/bin/bash
#SBATCH --job-name=rar-gauss-origin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gauss_origin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gauss_origin_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=parent
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gauss_origin.sbatch")
case "$mode" in
    parent) run=$base/runs/peak_parent_lepoch_1775998; flag=LCDM100_EPOCH_VERIFIED ;;
    zoom) run=$base/runs/peak_zoom_lepoch_1776336; flag=LCDM_ZOOM_EPOCH_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_gauss_origin_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Read one snapshot on L8. Tables only, no snapshots or backups." > output_policy.txt
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
ln -s "$run/output_00001/data_00001.h5" data.h5
cp "$run/output_00001/info_00001.txt" info.txt
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" archive "$rev" provenance/tools/{peak_gauss_origin,peak_gauss_shift,peak_gauss_total,peak_uniform_force,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
case "$mode" in
    parent) prev=$base/analysis/peak_gauss_cdm_1776592 ;;
    zoom) prev=$base/analysis/peak_gauss_cdm_1776610 ;;
esac
(cd "$prev";grep -Fxq GAUSS_CDM_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256;sha256sum --strict --status -c inputs.sha256)
cmp "$prev/info.txt" info.txt
cmp "$prev/target.json" target.json
cmp "$prev/source.txt" source.txt
cp "$prev/profile.tsv" cdm.tsv
cp "$prev/reference.tsv" .
prev=$base/analysis/peak_gauss_env_1776671
(cd "$prev";grep -Fxq GAUSS_ENV_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp "$prev/info.txt" info.txt
cp "$prev/pairs.npz" .
prev=$base/analysis/peak_gauss_shift_1776700
(cd "$prev";grep -Fxq GAUSS_SHIFT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$prev/shift.npz" previous.npz
sha256sum previous.npz pairs.npz cdm.tsv reference.tsv provenance/tools/*.py info.txt target.json "$run/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_gauss_origin.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json cdm.tsv reference.tsv total.tsv target.json shift.npz response.json origin.npz origin.json > artifacts.sha256
echo GAUSS_ORIGIN_VERIFIED > COMPLETE
