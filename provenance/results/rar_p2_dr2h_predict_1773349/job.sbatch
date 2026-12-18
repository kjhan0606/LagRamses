#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-predict
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_predict_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_predict_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_predictions.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_predict_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_dr2h_predictions,rar_paper2_wallaby_force,rar_paper2_wallaby_nfw,rar_paper2_wallaby_optical_geometry,ngc2403_fr02_periodic_boxes}.py provenance/results/{rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_groups_1773311/associations.csv,rar_p2_dr2h_sps_1773341/stellar_mass_profiles.csv,rar_p2_dr2h_sps_1773341/stellar_mass_summary.csv,rar_p2_dr2h_hi_1773203/hi_profiles.csv,wallaby_dr1_paper2_identity/nedd_group_distance_summary.csv} | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_predictions.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 accelerations.csv all_rings.csv inward.csv sensitivity.csv halo_summary.csv predictive_rings.csv hmf.csv draws.npz contract.json summary.txt > artifacts.sha256
echo DR2H_PREDICTIONS_VERIFIED > COMPLETE
