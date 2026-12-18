#!/bin/bash
#SBATCH --job-name=rar-initial-align
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_alignment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_alignment_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_alignment.sbatch")
out=$base/analysis/peak_parent_alignment_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
prior=$base/analysis/peak_parent_sites_1773452
(cd "$prior";grep -Fxq freeze_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_parent_sites_1773452/artifacts.sha256")
cp "$prior/sites.npz" .
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
(cd music;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_alignment,g434_initial_velocity,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar xf -
sha256sum sites.npz revision.txt job.sbatch provenance/tools/*.py music/{q,l}/ics/level_008/{ic_deltab,ic_velb?} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_alignment.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 alignment.npz summary.json > artifacts.sha256
echo INITIAL_ALIGNMENT_VERIFIED > COMPLETE
