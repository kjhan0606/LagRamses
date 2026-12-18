#!/bin/bash
#SBATCH --job-name=rar-q14-support
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_support_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_support_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_gas_support.sbatch")
case "$mode" in
    lcdm) run=$base/runs/peak_parent_lepoch_1775998; flag=LCDM100_EPOCH_VERIFIED ;;
    parent) run=$base/runs/peak_parent_qepoch_minmod_1774530; flag=Q100_EPOCH_VERIFIED ;;
    zoom) run=$base/runs/peak_dual_series_1776625; flag=DUAL_SERIES_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_gas_support_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Read one snapshot and measure leaf gas moments. Tables only, no snapshots or backups." > output_policy.txt
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
if [[ $mode == zoom ]];then
    (cd "$run";sha256sum --strict --status -c full.sha256)
fi
ln -s "$run" run
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" archive "$rev" provenance/tools/{peak_gas_support,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py target.json "$run/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_gas_support.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json > artifacts.sha256
echo GAS_MOMENTS_VERIFIED > COMPLETE
