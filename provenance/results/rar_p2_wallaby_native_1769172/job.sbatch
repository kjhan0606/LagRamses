#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-native
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_native_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_native_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
review_result=${2:-rar_p2_wallaby_counterparts_1768849}
expected=${3:-19}
native_limit_mib=${4:-180}
review_path=provenance/results/$review_result/visual_review.csv
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_native_optical.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$((6*1024**3))"
out=$base/analysis/rar_p2_wallaby_native_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_native_optical.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv "$review_path" | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_native_optical.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv "$review_path" products --expected "$expected" --native-limit-mib "$native_limit_mib" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 native_manifest.csv ancillary_manifest.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_NATIVE_OPTICAL_RETRIEVAL_FINISHED > COMPLETE
