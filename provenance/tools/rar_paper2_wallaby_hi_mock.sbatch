#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-hi-mock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_hi_mock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_hi_mock_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_hi_mock.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
mom=$base/rar_p2_wallaby_maps_1768714
chan=$base/rar_p2_wallaby_chancount_1768961
for parent in "$mom" "$chan"; do (cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256); done
out=$base/rar_p2_wallaby_hi_mock_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry,rar_paper2_wallaby_hi_mock}.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv provenance/results/wallaby_dr1_paper2_source_quality | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv "$mom/manifest.csv" "$chan/manifest.csv" job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_hi_mock.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_optgeom_1769032/geometry_fits.csv provenance/results/wallaby_dr1_paper2_source_quality/quality.csv "$mom/manifest.csv" "$chan/manifest.csv" "$mom/maps" "$chan/channel_count" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 mock_recovery.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_HI_MOCK_COMPLETE > COMPLETE
