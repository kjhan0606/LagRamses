#!/bin/bash
#SBATCH --job-name=rar-p3-z71-l
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=40:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_z71_l_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_z71_l_%j.err
set -Eeuo pipefail
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
model=l
rev=${1:?full commit}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
stage=z71
case ${2:-standard} in
    standard) cadence=standard ;;
    half) cadence=half ;;
    *) exit 2 ;;
esac
source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_resume.sh")
grep -Fxq "$marker" "$root/COMPLETE"
