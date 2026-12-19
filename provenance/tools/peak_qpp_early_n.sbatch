#!/bin/bash
#SBATCH --job-name=rar-qpp-n-early
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=05:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_early_n_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_early_n_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
model=n
rev=${1:?full commit}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_early.sh")
grep -Fxq "QPP_EARLY_VERIFIED $model" "$root/COMPLETE"
