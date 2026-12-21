#!/bin/bash
#SBATCH --job-name=rar-t14-step-n
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_first_n_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_first_n_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
model=n
[[ $rev =~ ^[0-9a-f]{40}$ ]]
source <(git -C "$repo" show "$rev:provenance/tools/peak_tier_first.sh")
# The sourced runner uses the q input tree for both gas-only branches.
grep -Fxq "TIER_STEP_VERIFIED n" "$root/COMPLETE"
