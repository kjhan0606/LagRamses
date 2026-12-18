#!/bin/bash
#SBATCH --job-name=rar-frame-summary
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_frame_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_frame_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_frame_summary.sbatch")
out=$base/ic1954_frame_summary_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ic1954_frame_summary.py" > measure.py
[[ $2 =~ ^[0-9]+$ ]]
src=$base/ic1954_blind_$2
(cd "$src";grep -Fxq frame mode.txt;grep -Fxq IC1954_BLIND_PREDICTIONS_COMPLETE COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src/predictions/frames.csv" .
sha256sum measure.py frames.csv "$src/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py
sha256sum job.sbatch revision.txt inputs.sha256 comparison.tsv summary.json > artifacts.sha256
echo FRAME_COMPARISON_VERIFIED > COMPLETE
