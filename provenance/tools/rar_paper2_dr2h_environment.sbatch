#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-environment
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_environment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_environment_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_environment.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_environment_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
parent=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_groups_1773311
(cd "$parent"; grep -Fxq DR2H_GROUP_SCREEN_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$parent"/{kt.txt,members.csv,associations.csv} .
git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_environment.py" > environment.py
sha256sum environment.py job.sbatch revision.txt kt.txt members.csv associations.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB environment.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 companions.csv summary.txt > artifacts.sha256
echo DR2H_ENVIRONMENT_VERIFIED > COMPLETE
