#!/bin/bash
#SBATCH --job-name=rar-bend-grid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_disc_bend_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_disc_bend_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_disc_bend_resolution.sbatch")
parent=$base/audits/rar_native_disc_1275827
root=$base/audits/rar_disc_bend_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
printf '%s\n' "$1" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$1:provenance/tools/rar_disc_bend_resolution.py" > analyze.py
printf '%s  %s\n' 20b8b4f2ff68008da62796bea29a8ebd06842bedf29ac4a25335050021bf54a4 "$parent/result.json" 9382a73f1456465c66f41a9d8c835a04e72edda2a133f37123fa8998be177597 "$parent/rotation_rar.csv" > inputs.sha256
sha256sum -c inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B analyze.py "$parent" > summary.json
sha256sum summary.json bends.csv revision.txt job.sbatch analyze.py > results.sha256
echo COMPLETE > COMPLETE
