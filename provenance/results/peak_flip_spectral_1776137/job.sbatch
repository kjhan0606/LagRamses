#!/bin/bash
#SBATCH --job-name=rar-flip-spec
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_spectral_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_spectral_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_flip_spectral.sbatch")
out=$base/analysis/peak_flip_spectral_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{peak_flip_spectral,peak_uniform_force,peak_growth_projection,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
ln -s "$base/runs/peak_parent_qepoch_minmod_1774530" original
ln -s "$base/initial_conditions/peak_flip_ic_1776080" flip
(cd original;grep '  ic8/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
(cd flip;sha256sum --strict --status -c artifacts.sha256 products.sha256)
git -C "$repo" show "$rev:provenance/results/peak_flip_response_1776122/summary.json" > forecast.json
sha256sum original/ic8/ic_deltab flip/ic8/ic_deltab forecast.json job.sbatch revision.txt provenance/tools/*.py tests/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_flip_spectral.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json inputs.sha256 job.sbatch revision.txt > artifacts.sha256
echo FLIP_SPECTRAL_VERIFIED > COMPLETE
