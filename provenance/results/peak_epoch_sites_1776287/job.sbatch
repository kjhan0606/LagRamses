#!/bin/bash
#SBATCH --job-name=rar-site-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_sites_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_epoch_sites.sbatch")
out=$base/analysis/peak_epoch_sites_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
l=$base/runs/peak_parent_lepoch_1775998
q=$base/runs/peak_parent_qepoch_minmod_1774530
prior=$base/analysis/peak_lcdm_tidal_1776070
sites=$base/analysis/peak_parent_sites_1773452
for d in "$l" "$q" "$prior" "$sites";do
    (cd "$d";test -f COMPLETE;sha256sum --strict --status -c artifacts.sha256)
done
for d in "$prior" "$sites";do
    cmp "$d/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/${d##*/}/artifacts.sha256")
done
cp "$prior"/{clock.txt,l.info,q.info,l.json,q.json,pilot.tsv,q.tsv} .
cp "$sites/sites.npz" .
cmp "$l/summary.json" l.json
cmp "$l/output_00001/info_00001.txt" l.info
cmp "$q/output_00001/info_00001.txt" q.info
ln -s "$l/output_00001/data_00001.h5" data.h5
ln -s "$q/output_00001/data_00001.h5" q.h5
git -C "$repo" archive "$1" provenance/tools/{peak_epoch_sites,peak_uniform_force,peak_lcdm_tidal,peak_l13_matter,lcdm_g434_trace_density,lcdm_g434_music_replay,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum provenance/tools/*.py *.info l.json q.json q.tsv pilot.tsv *.h5 sites.npz clock.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_epoch_sites.py > summary.json
cmp "$prior/sites.tsv" sites.tsv
cmp groups.tsv <(git -C "$repo" show "$rev:provenance/results/peak_epoch_sites_1776276/groups.tsv")
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 support.tsv groups.tsv summary.json sites.tsv > artifacts.sha256
echo PAIRED_SITE_FIELDS_VERIFIED > COMPLETE
