#!/bin/bash
#SBATCH --job-name=rar-ap-gravity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_aperture_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_aperture_gravity_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_aperture_gravity.sbatch")
case "$mode" in
    q) run=$base/runs/peak_parent_qepoch_minmod_1774530; flag=Q100_EPOCH_VERIFIED ;;
    l) run=$base/runs/peak_parent_lepoch_1775998; flag=LCDM100_EPOCH_VERIFIED ;;
    early) run=$base/runs/peak_zoom_lepoch_1776871; flag=LCDM_ZOOM_EARLY_VERIFIED ;;
    qzoom) run=$base/runs/peak_dual_series_1776625; flag=DUAL_SERIES_VERIFIED ;;
    nzoom) run=$base/runs/peak_dual_newton_1777551; flag=DUAL_NEWTON_VERIFIED ;;
    *) exit 2 ;;
esac
args=()
extra=()
tag=peak_aperture_gravity
if [[ ${3:-} == interior ]];then
    [[ $mode == qzoom || $mode == nzoom ]]
    args=(interior)
fi
if [[ ${3:-} == fixed* ]];then
    [[ $mode == l ]]
    tag=peak_fixed_radial
    args=(fixed)
    extra=(fixed.tsv)
    case $3 in
        fixed) ;;
        fixed_coarse) run=$base/runs/peak_parent_lepoch_1774585 ;;
        *) exit 2 ;;
    esac
fi
out=$base/analysis/${tag}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Read one snapshot on native leaves. Tables only, no snapshots or backups." > output_policy.txt
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
if [[ $mode == qzoom || $mode == nzoom ]];then
    (cd "$run";sha256sum --strict --status -c full.sha256)
fi
ln -s "$run" run
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
git -C "$repo" archive "$rev" provenance/tools/{peak_aperture_gravity,peak_uniform_force,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py target.json "$run/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_aperture_gravity.py "$mode" "${args[@]}" > summary.json
if [[ ${3:-} == fixed ]];then
    old=$base/analysis/peak_aperture_gravity_1776896
    (cd "$old";sha256sum --strict --status -c artifacts.sha256)
    cmp "$old/gravity.tsv" gravity.tsv
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json gravity.tsv "${extra[@]}" > artifacts.sha256
echo APERTURE_GRAVITY_VERIFIED > COMPLETE
