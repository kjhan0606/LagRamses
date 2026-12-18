#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-structure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_structure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_structure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_structure.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_structure_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
parent=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_predict_1773349
(cd "$parent"; grep -Fxq DR2H_PREDICTIONS_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
shape=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_shape_1773557
(cd "$shape"; grep -Fxq DR2H_SHAPE_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$parent/draws.npz" "$shape/shape.csv" .
git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_structure.py" > plot.py
sha256sum revision.txt job.sbatch plot.py draws.npz shape.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$out/mplconfig"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 structure.pdf structure.png shape.csv > artifacts.sha256
echo DR2H_STRUCTURE_VERIFIED > COMPLETE
