#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-optical
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_optical_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_optical_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
retry_job=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_optical.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
first=$base/rar_p2_dr2h_maps_1769277
retry=$base/rar_p2_dr2h_maps_$retry_job
for parent in "$first" "$retry"; do (cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256); done
out=$base/rar_p2_dr2h_optical_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_dr2h_optical,rar_paper2_wallaby_counterparts,rar_paper2_wallaby_optical_preview}.py provenance/results/wallaby_dr2h_paper2_frame/frame.csv provenance/results/wallaby_dr2h_paper2_xsc provenance/results/wallaby_dr1_paper2_{dr10_footprint,decaps_footprint} | tar xf -
for parent in provenance/results/wallaby_dr2h_paper2_xsc provenance/results/wallaby_dr1_paper2_dr10_footprint provenance/results/wallaby_dr1_paper2_decaps_footprint; do (cd "$parent" && sha256sum --strict --status -c inputs.sha256); done
sha256sum provenance/tools/*.py provenance/results/*/*.csv provenance/results/*/*.fits "$first"/{map_audit,manifest}.csv "$retry"/{map_audit,manifest}.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="$out/mplconfig"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_dr2h_optical.py provenance/results/wallaby_dr2h_paper2_frame/frame.csv "$first" "$retry" provenance/results/wallaby_dr1_paper2_dr10_footprint provenance/results/wallaby_dr1_paper2_decaps_footprint/color.fits provenance/results/wallaby_dr2h_paper2_xsc/xsc.csv > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 merged_audit.csv merged_manifest.csv footprint.csv manifest.csv decaps_manifest.csv counterparts.csv xsc_matches.csv optical_hi_review.pdf summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR2H_PAPER2_OPTICAL_REVIEW_COMPLETE > COMPLETE
