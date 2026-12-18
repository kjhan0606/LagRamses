#!/bin/bash
#SBATCH --job-name=rar-dr2h-select
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_select_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_select_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_candidates.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_select_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
base=/gpfs/kjhan/RAR_QUMOND/analysis
opt=$base/rar_p2_dr2h_profiles_1773173
hi=$base/rar_p2_dr2h_hi_1773203
(cd "$opt"; grep -Fxq WALLABY_DR2H_OPTICAL_PROFILES_COMPLETE COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$hi"; grep -Fxq WALLABY_DR2H_HI_PROFILES_COMPLETE COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_{dr2h_candidates,wallaby_optical_geometry}.py provenance/results/{rar_p2_dr2h_optical_1769304/merged_audit.csv,rar_p2_dr2h_confusion_1773318/review_flags.csv} | tar xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*.csv "$opt"/{requests,geometry_summary,geometry_fits,stellar_profiles}.csv "$hi"/{hi_summary,hi_fits}.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_candidates.py "$opt" "$hi" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 decisions.csv candidates.csv summary.txt > artifacts.sha256
echo DR2H_SELECTION_CHECKED > COMPLETE
