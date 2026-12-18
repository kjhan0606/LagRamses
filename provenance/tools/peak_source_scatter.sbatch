#!/bin/bash
#SBATCH --job-name=rar-source-scatter
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_scatter_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_source_scatter_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_source_scatter.sbatch")
out=$base/analysis/peak_source_scatter_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_source_scatter.py" > measure.py
for job in 1776458 1776475;do
    d=$base/analysis/peak_fixed_source_$job
    (cd "$d";grep -Fxq FIXED_SOURCE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256;grep -E '  (sites.npz|pilot.tsv)$' inputs.sha256 | sha256sum -c -)
    cmp "$d/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_fixed_source_$job/artifacts.sha256")
    ln -s "$d" "$(cat "$d/mode.txt")"
done
for f in sites.npz pilot.tsv;do cmp "baseline/$f" "coarse/$f";cp "baseline/$f" .;done
sha256sum job.sbatch revision.txt measure.py pilot.tsv sites.npz {baseline,coarse}/artifacts.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt measure.py pilot.tsv inputs.sha256 summary.json > artifacts.sha256
echo SOURCE_SCATTER_VERIFIED > COMPLETE
