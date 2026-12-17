#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-retry-review
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_retry_review_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_retry_review_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_retry_review.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
hi=$base/rar_p2_wallaby_maps_1768714
opt=$base/rar_p2_wallaby_retry_1768897
for parent in "$hi" "$opt"; do (cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256); done
out=$base/rar_p2_wallaby_retry_review_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_wallaby_counterparts,rar_paper2_wallaby_retry_review}.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_counterparts_1768849/xsc_matches.csv | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv "$hi/manifest.csv" "$opt/manifest.csv" job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$out/mplconfig"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_retry_review.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_counterparts_1768849/xsc_matches.csv "$opt/manifest.csv" "$hi/manifest.csv" "$opt/previews" "$hi/maps" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.txt retry_optical_hi_review.pdf retry_sheet_*.png > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_RETRY_REVIEW_COMPLETE > COMPLETE
