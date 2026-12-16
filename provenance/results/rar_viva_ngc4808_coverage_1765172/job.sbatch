#!/bin/bash
#SBATCH --job-name=rar-viva4808-mom0
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_viva_ngc4808_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_viva_ngc4808_coverage_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_viva_ngc4808_coverage.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_viva_ngc4808_coverage_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_viva_ngc4808_coverage.py \
    provenance/tools/rar_wallaby_{dr2_screen,mom0_geometry,resolution_support}.py \
    provenance/results/rar_wallaby_dr2_screen_1765059/screen.csv \
    provenance/results/wallaby_dr2_mom0_inputs/files.csv | tar xf -
prefix=$project/data/vertico/ngc4808/NGC4808_viva_hi_15as_np_round_reproj_mom0
printf '%s  %s\n' \
    31c9993cde9af041d8ee7a184e9b6455ca34ac6f1e66bce65199d171e3e1d8ad "${prefix}_Jyb-1kms-1.fits" \
    39fdde9bbfa7ead815a84d83a91c05e198c7c868c3aed4dbc40d9b43c4db6569 "${prefix}_SN.fits" \
    335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357 "$project/data/mhongoose/w1_screen/s4g.csv" > inputs.sha256
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*.csv >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/rar_viva_ngc4808_coverage.py coverage.csv > beam.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 beam.txt coverage.csv > artifacts.sha256
printf '%s\n' VIVA_NGC4808_COVERAGE_COMPLETE > COMPLETE
