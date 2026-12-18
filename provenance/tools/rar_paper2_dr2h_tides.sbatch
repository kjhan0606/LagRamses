#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-tides
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_tides_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_tides_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_tides.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_tides_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_dr2h_tides,rar_paper2_wallaby_efe,rar_paper2_wallaby_force,ngc2403_fr02_periodic_boxes,analyze_qumond_spherical_reference}.py provenance/results/{rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_hi_1773203/hi_profiles.csv} provenance/results/rar_p2_dr2h_sps_1773341/stellar_mass_profiles.csv provenance/results/rar_p2_dr2h_predict_1773349/accelerations.csv provenance/results/{rar_p2_dr2h_environment_1773434/companions.csv,rar_p2_dr2h_profiles_1773173/geometry_summary.csv,rar_p2_dr2h_efe_1773394/efe_rings.csv} | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_dr2h_tides.py > progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 tides.csv summary.json progress.txt > artifacts.sha256
echo DR2H_STELLAR_TIDES_VERIFIED > COMPLETE
