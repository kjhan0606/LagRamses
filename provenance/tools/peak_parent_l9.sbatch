#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --job-name=rar-parent-l9
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=08:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_z9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_z9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_l9.sbatch")
test "$branch" = l
run=$base/runs/peak_parent_z9_$SLURM_JOB_ID
cd "$run"
cp "$0" lcdm.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_parent_z9.sbatch" > common.sbatch
exec /bin/bash common.sbatch "$@"
