#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-chancount
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_confusion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_confusion_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_confusion.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_confusion_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_paper2_dr2h_confusion,rar_wallaby_mom0_fetch,rar_paper2_wallaby_maps,rar_paper2_wallaby_channel_count,rar_paper2_wallaby_optical_geometry}.py provenance/results/{rar_p2_dr2h_overlap_1773240/overlap.csv,wallaby_dr2h_paper2_frame/frame.csv,rar_p2_dr2h_chancount_1773200/manifest.csv} | tar xf -
cp /gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_confusion_1773301/{neighbour.csv,WALLABY_J130314-172514_NGC_5044_High-Res_TR1_chan.fits} .
sha256sum provenance/tools/*.py provenance/results/*/*.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_confusion.py /gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_chancount_1773200/channel_count
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 neighbour.csv pairs.csv > artifacts.sha256
echo DR2H_PIXEL_OVERLAP_VERIFIED > COMPLETE
