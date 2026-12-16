#!/bin/bash
#SBATCH --job-name=rar-ic1954-box-score
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_spatial_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_spatial_summary_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full revision}
job=${2:?Pass the spatial force job ID}
[[ "$job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_spatial_summary.sbatch")
parent=$base/ic1954_blind_$job
baseline=$base/ic1954_blind_1765710
for directory in "$parent" "$baseline"; do
    (cd "$directory"; grep -Fxq IC1954_BLIND_PREDICTIONS_COMPLETE COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
done
grep -Fxq spatial "$parent/mode.txt"
out=$base/ic1954_spatial_summary_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{ic1954_spatial_summary,ic1954_blind_summary}.py | tar -xf -
sha256sum revision.txt job.sbatch provenance/tools/*.py \
    "$parent/artifacts.sha256" "$baseline/artifacts.sha256" > inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ic1954_spatial_summary.py \
    "$parent/predictions" "$baseline/predictions" summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json > artifacts.sha256
printf 'IC1954_SPATIAL_SUMMARY_COMPLETE\n' > COMPLETE
