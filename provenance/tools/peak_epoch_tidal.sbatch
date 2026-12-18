#!/bin/bash
#SBATCH --job-name=rar-epoch-tidal
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_tidal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_tidal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; branch=$2
case "$branch" in
    qfine) branch=q;root=$base/runs/peak_parent_qepoch_minmod_fine_1776009;;
    q) root=$base/runs/peak_parent_qepoch_minmod_1774530;;
    n) root=$base/runs/peak_parent_nepoch_minmod_1774584;;
    test) branch=n;root=$base/runs/peak_parent_nepoch_1773595;;
    *) exit 2;;
esac
out=$base/analysis/peak_epoch_tidal_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_epoch_tidal.sbatch")
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$root";grep -Fxq "${branch^^}100_EPOCH_VERIFIED" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $2 != test ]];then grep -Fxq ' slope_type=1' "$root/effective.nml";fi
echo "$root" > origin.txt
cp "$root/summary.json" epoch.json
ln -s "$root/output_00001/data_00001.h5" data.h5
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/pilot.tsv" > pilot.tsv
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_tidal,peak_uniform_force,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py pilot.tsv origin.txt epoch.json data.h5 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_tidal.py "$branch" "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch origin.txt pilot.tsv sites.tsv summary.json epoch.json > artifacts.sha256
echo EPOCH_TIDAL_VERIFIED > COMPLETE
