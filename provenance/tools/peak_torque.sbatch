#!/bin/bash
#SBATCH --job-name=rar-torque
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_torque_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_torque_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_torque.sbatch")
out=$base/analysis/peak_torque_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
l=$base/runs/peak_parent_lepoch_1775998
q=$base/runs/peak_parent_qepoch_minmod_1774530
prior=$base/analysis/peak_lcdm_tidal_1776070
mode=${2:-baseline}
case "$mode" in
    baseline) ;;
    coarse) l=$base/runs/peak_parent_lepoch_1774585; prior=$base/analysis/peak_lcdm_tidal_1775984 ;;
    qfine) q=$base/runs/peak_parent_qepoch_minmod_fine_1776009 ;;
    *) exit 2 ;;
esac
echo "$mode" > mode.txt
sites=$base/analysis/peak_parent_sites_1773452
for d in "$l" "$q" "$prior" "$sites";do
    (cd "$d";test -f COMPLETE;sha256sum --strict --status -c artifacts.sha256)
done
for d in "$prior" "$sites";do
    cmp "$d/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/${d##*/}/artifacts.sha256")
done
cp "$prior"/{clock.txt,l.info,q.info,l.json,q.json,pilot.tsv,q.tsv} .
if [[ $mode == qfine ]];then
    original=$base/analysis/peak_torque_1776848
    (cd "$original";grep -Fxq GAS_TORQUE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    ln -s "$original" original
    fine=$base/analysis/peak_epoch_tidal_1776017
    (cd "$fine";grep -Fxq EPOCH_TIDAL_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cmp "$fine/pilot.tsv" pilot.tsv
    cmp "$fine/epoch.json" "$q/summary.json"
    cmp q.json <(git -C "$repo" show "$rev:provenance/results/peak_epoch_tidal_1775951/summary.json")
    cp q.json original_q.json
    cp "$fine/summary.json" q.json
    cp "$fine/sites.tsv" q.tsv
    cp "$q/output_00001/info_00001.txt" q.info
fi
cp "$sites/sites.npz" .
cmp "$l/summary.json" l.json
cmp "$l/output_00001/info_00001.txt" l.info
cmp "$q/output_00001/info_00001.txt" q.info
ln -s "$l/output_00001/data_00001.h5" data.h5
ln -s "$q/output_00001/data_00001.h5" q.h5
git -C "$repo" archive "$1" provenance/tools/{peak_torque,peak_torque_kernel,peak_fixed_source,peak_epoch_sites,peak_uniform_force,peak_lcdm_tidal,peak_l13_matter,lcdm_g434_trace_density,lcdm_g434_music_replay,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py *.info l.json q.json q.tsv pilot.tsv *.h5 sites.npz clock.txt > inputs.sha256
if [[ $mode == qfine ]];then sha256sum original_q.json original/torque_*.npz >> inputs.sha256;fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_torque.py > summary.json
if [[ $mode != qfine ]];then cmp "$prior/sites.tsv" sites.tsv;fi
if [[ $mode == baseline ]];then
cmp groups.tsv <(git -C "$repo" show "$rev:provenance/results/peak_epoch_sites_1776276/groups.tsv")
fi
sha256sum --strict --status -c inputs.sha256
sha256sum mode.txt job.sbatch revision.txt inputs.sha256 support.tsv groups.tsv cross.tsv residuals.txt torque.json torque_*.npz summary.json sites.tsv > artifacts.sha256
echo GAS_TORQUE_VERIFIED > COMPLETE
