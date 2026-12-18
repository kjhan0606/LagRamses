#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-chancount
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_groups_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_groups_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_groups.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_groups_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
parent=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_profiles_1773173
(cd "$parent"; grep -Fxq WALLABY_DR2H_OPTICAL_PROFILES_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$parent/geometry_summary.csv" .
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_dr2h_groups,rar_paper2_wallaby_optical_geometry}.py provenance/results/{wallaby_dr2h_paper2_frame/frame.csv,wallaby_dr1_paper2_identity/kt_group_matches.csv} | tar xf -
curl -fsSL --max-time 90 --max-filesize 10000000 https://content.cld.iop.org/journals/0004-637X/843/1/16/revision1/apjaa76dbt3_mrt.txt -o kt.txt
echo 'a45590d058a78f2d335f1bbcd19831ff5f27a445f9f589aa26ae79e96924da89  kt.txt' | sha256sum --strict --status -c -
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt kt.txt geometry_summary.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_groups.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 associations.csv members.csv summary.txt > artifacts.sha256
echo DR2H_GROUP_SCREEN_COMPLETE > COMPLETE
