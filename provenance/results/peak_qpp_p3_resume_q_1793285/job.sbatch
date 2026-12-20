#!/bin/bash
#SBATCH --job-name=rar-p3-restart-q
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_resume_q_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_resume_q_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
model=q
rev=${1:?full commit}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume.sh")
grep -Fxq "QPP_P3_RESUME_VERIFIED $model" "$root/COMPLETE"
