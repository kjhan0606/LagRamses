#!/bin/bash
#SBATCH --job-name=rar-motion100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_site_motion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_site_motion_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_site_motion.sbatch")
out=$base/analysis/peak_site_motion_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
verify() (cd "$1";grep -Fxq "$2" COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
verify music PAIRED_PARENT_FIELDS_VERIFIED
prior=$base/analysis/peak_site_transport_1774616
verify "$prior" INITIAL_SITE_TRANSPORT_VERIFIED
cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_site_transport_1774616/artifacts.sha256")
cp "$prior"/{sites,rates}.npz .
git -C "$repo" archive "$rev" provenance/tools/{peak_site_motion,peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum revision.txt job.sbatch sites.npz rates.npz provenance/tools/*.py music/{q,l}/ics/level_008/ic_{deltab,velb?} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_site_motion.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 motion.npz summary.json > artifacts.sha256
echo SITE_MOTION_VERIFIED > COMPLETE
