#!/bin/bash
#SBATCH --job-name=rar-gas-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=20G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_projection_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gas_projection.sbatch")
case "$mode" in
    parent) run=$base/runs/peak_parent_lepoch_1775998; flag=LCDM100_EPOCH_VERIFIED ;;
    zoom) run=$base/runs/peak_zoom_lepoch_1776336; flag=LCDM_ZOOM_EPOCH_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_gas_projection_$SLURM_JOB_ID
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
git -C "$repo" show "$rev:provenance/results/peak_epoch_sites_1776276/sites.tsv" > sites.tsv
git -C "$repo" archive "$rev" provenance/tools/{peak_gas_projection,peak_inner_increment,peak_zoom_field,peak_uniform_force,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
prev=$base/analysis/peak_fixed_source_1776458
(cd "$prev";grep -Fxq FIXED_SOURCE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256;grep "  pilot.tsv$" inputs.sha256 | sha256sum -c -)
cp "$prev"/{pilot.tsv,pilot_2.npy,pilot_4.npy} .
sha256sum pilot* provenance/tools/*.py info.txt target.json sites.tsv "$run/artifacts.sha256" > inputs.sha256
if [[ $mode == zoom ]];then
    cover=$base/analysis/peak_zoom_coverage_1777650
    (cd "$cover";grep -Fxq CDM_COVERAGE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cp "$cover/summary.json" coverage.json
    sha256sum coverage.json >> inputs.sha256
fi
source_id=1777662
if [[ $mode == zoom ]];then source_id=1777663;fi
prior=$base/analysis/peak_inner_increment_$source_id
(cd "$prior";grep -Fxq INNER_DIFFERENCES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$prior/inner.json" previous.json
sha256sum previous.json >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_field.py "$mode" split > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json sites.tsv fixed.json inner.json > artifacts.sha256
echo GAS_PROJECTION_VERIFIED > COMPLETE
