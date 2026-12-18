#!/bin/bash
#SBATCH --job-name=rar-ref-sites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_sites_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_sites.sbatch")
out=$base/analysis/peak_reference_sites_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
verify() (cd "$1";grep -Fxq "$2" COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
ln -s "$base/initial_conditions/peak_reference_ic_1781020" music
verify music PAIRED_REFERENCE_FIELDS_VERIFIED
prior=$base/analysis/peak_zoom_sites_1774962
verify "$prior" REGISTERED_SITES
cmp "$prior/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_zoom_sites_1774962/artifacts.sha256")
cp "$prior"/{sites.npz,motion.npz,pilot.tsv} .
git -C "$repo" archive "$rev" provenance/tools/{peak_zoom_apertures,peak_parent_pair,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
git -C "$repo" show "$rev:provenance/results/peak_zoom_apertures_1774990/values.npz" > pilot_values.npz
cmp music/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
sha256sum revision.txt job.sbatch pilot_values.npz music/comparison.json sites.npz motion.npz pilot.tsv provenance/tools/*.py music/{q,l}/ics/level_008/ic_{deltab,velb?} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_apertures.py --reference > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 values.npz apertures.tsv summary.json > artifacts.sha256
echo APERTURES_VERIFIED > COMPLETE
