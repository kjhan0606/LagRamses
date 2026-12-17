#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-retry
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_retry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_retry_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
native_job=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_optical_retry.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_wallaby_retry_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_wallaby_optical_preview,rar_paper2_wallaby_optical_retry}.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_optical_1768746/manifest.csv provenance/results/rar_p2_wallaby_footprint_1768864/footprint.csv | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_optical_retry.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_footprint_1768864/footprint.csv provenance/results/rar_p2_wallaby_optical_1768746/manifest.csv "/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_wallaby_native_$native_job/native_manifest.csv" previews > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 manifest.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_OPTICAL_RETRY_FINISHED > COMPLETE
