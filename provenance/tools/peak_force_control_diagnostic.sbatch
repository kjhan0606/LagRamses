#!/bin/bash
#SBATCH --job-name=rar-force-control
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_control_diagnostic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_control_diagnostic_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=/gpfs/kjhan/RAR_QUMOND/analysis/peak_gravity_pair_1777587
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_force_control_diagnostic_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_force_control_diagnostic.sbatch")
git -C "$repo" show "$1:provenance/tools/peak_force_control_diagnostic.py" > check.py
(cd "$src";grep -Fxq GRAVITY_PAIR_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$src/paired.tsv" paired.tsv
cp "$src/summary.json" input_summary.json
cp "$src/artifacts.sha256" source_artifacts.sha256
cp "$0" job.sbatch
echo "$1" > revision.txt
sha256sum job.sbatch revision.txt check.py paired.tsv input_summary.json source_artifacts.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB check.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt check.py inputs.sha256 summary.json > artifacts.sha256
echo PEAK_FORCE_CONTROL_VERIFIED > COMPLETE
