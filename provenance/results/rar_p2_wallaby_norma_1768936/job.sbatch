#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-norma
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_norma_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_norma_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_norma_preview.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_wallaby_norma_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_norma_preview.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/wallaby_dr1_paper2_decaps_footprint | tar xf -
(cd provenance/results/wallaby_dr1_paper2_decaps_footprint && sha256sum --strict --status -c inputs.sha256)
sha256sum provenance/tools/*.py provenance/results/*/*.csv provenance/results/wallaby_dr1_paper2_decaps_footprint/color.fits job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_norma_preview.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/wallaby_dr1_paper2_decaps_footprint/color.fits previews > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 norma_manifest.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_NORMA_PREVIEW_FINISHED > COMPLETE
