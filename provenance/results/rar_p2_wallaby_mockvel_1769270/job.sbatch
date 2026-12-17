#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-mockvel
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_mockvel_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_mockvel_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_mock_velocity.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
mom=$base/rar_p2_wallaby_maps_1768714
chan=$base/rar_p2_wallaby_chancount_1768961
nfw=$base/rar_p2_wallaby_nfw_1769197
for parent in "$mom" "$chan" "$nfw"; do (cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256); done
out=$base/rar_p2_wallaby_mockvel_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_wallaby_mock_velocity,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry}.py provenance/results/rar_p2_wallaby_hi_radial_1769068/{provisional_candidates,hi_profiles}.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv provenance/results/wallaby_dr1_paper2_flux/flux.csv provenance/results/wallaby_dr1_paper2_identity/kt_group_matches.csv | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv "$mom/manifest.csv" "$chan/manifest.csv" "$nfw/draws.npz" job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_mock_velocity.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv provenance/results/rar_p2_wallaby_hi_radial_1769068/hi_profiles.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv "$mom/manifest.csv" "$chan/manifest.csv" provenance/results/wallaby_dr1_paper2_flux/flux.csv provenance/results/wallaby_dr1_paper2_identity/kt_group_matches.csv "$nfw/draws.npz" "$mom/maps" "$chan/channel_count" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 dipole_summary.csv covariance.csv mock_power.csv dipole_predictions.npz contract.json summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_CONDITIONAL_MOCK_VELOCITY_COMPLETE > COMPLETE
