#!/bin/bash
#SBATCH --job-name=rar-mw-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_mw_vertical_precision_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_mw_vertical_precision.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_mw_vertical_precision_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
file=provenance/results/rar_mw_vertical_1764858/forces.csv
script=provenance/tools/rar_mw_vertical_precision.py
git -C "$repo" archive "$rev" "$file" "$script" | tar xf -
sha256sum "$file" "$script" job.sbatch revision.txt > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB "$script" "$file" precision.csv windows.csv
sha256sum --strict --status -c inputs.sha256
sha256sum precision.csv windows.csv inputs.sha256 > artifacts.sha256
printf '%s\n' RAR_MW_VERTICAL_PRECISION_COMPLETE > COMPLETE
