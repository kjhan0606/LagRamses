#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-sps
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_sps_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_sps_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_sps.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_wallaby_sps_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_sps.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/rar_p2_wallaby_optgeom_1769032/stellar_profiles.csv provenance/results/wallaby_dr1_paper2_reddening provenance/results/wallaby_dr1_paper2_sps_templates | tar xf -
for input in provenance/results/wallaby_dr1_paper2_{reddening,sps_templates}; do (cd "$input" && sha256sum --strict --status -c inputs.sha256); done
sha256sum provenance/tools/*.py provenance/results/*/*.csv provenance/results/wallaby_dr1_paper2_sps_templates/{*.fits,*.par} job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_sps.py provenance/results/rar_p2_wallaby_hi_radial_1769068/provisional_candidates.csv provenance/results/rar_p2_wallaby_optgeom_1769032/stellar_profiles.csv provenance/results/wallaby_dr1_paper2_reddening/reddening.csv provenance/results/wallaby_dr1_paper2_sps_templates > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 stellar_mass_profiles.csv stellar_mass_summary.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_SPS_COMPLETE > COMPLETE
