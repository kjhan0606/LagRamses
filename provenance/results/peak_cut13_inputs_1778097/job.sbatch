#!/bin/bash
#SBATCH --job-name=rar-cut13-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_inputs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_inputs_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_inputs.sbatch")
out=$base/analysis/peak_cut13_inputs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_dual_l14_1776485" prior
(cd prior;grep -Fxq DUAL_MASK_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" show "$1:provenance/tools/peak_cut13_inputs.py" > check.py
sha256sum prior/{inputs,artifacts}.sha256 check.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB check.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo CUT13_INPUTS_VERIFIED > COMPLETE
