#!/bin/bash
#SBATCH --job-name=rar-r2-early-n
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_early_n_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_early_n_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
model=n
[[ $rev =~ ^[0-9a-f]{40}$ ]]
source <(git -C "$repo" show "$rev:provenance/tools/peak_r2_early.sh")
grep -Fxq "R2_EARLY_VERIFIED $model" "$root/COMPLETE"
