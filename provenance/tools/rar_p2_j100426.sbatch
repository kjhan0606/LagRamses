#!/bin/bash
#SBATCH --job-name=rar-p2-j100426
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j100426_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j100426_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_force.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_j100426_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_p2_j100426,rar_paper2_wallaby_force,rar_paper2_wallaby_sps,ngc2403_fr02_periodic_boxes}.py provenance/results/{rar_p2_j100426_foreground,rar_p2_wallaby_audit_1768732/map_audit.csv,rar_p2_wallaby_optgeom_additional_20261217/stellar_profiles.csv,rar_p2_wallaby_hi_radial_1769213/hi_summary.csv,rar_p2_wallaby_hi_radial_1769213/hi_profiles.csv,wallaby_dr1_paper2_sps_templates} | tar xf -
(cd provenance/results/wallaby_dr1_paper2_sps_templates;sha256sum --strict --status -c inputs.sha256)
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_p2_j100426.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt *.csv summary.txt > artifacts.sha256
echo J100426_FLAG4_CONDITIONAL > COMPLETE
