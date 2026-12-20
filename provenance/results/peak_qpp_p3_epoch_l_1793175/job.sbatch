#!/bin/bash
#SBATCH --job-name=rar-qpp-p3-epoch-l
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_epoch_l_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_epoch_l_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
model=l
rev=${1:?full commit}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
test "$2" = p3
source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_early.sh")
grep -Fxq "QPP_P3_EPOCH_VERIFIED $model" "$root/COMPLETE"
