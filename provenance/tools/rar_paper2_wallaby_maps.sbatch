#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-maps
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_maps_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_maps_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_maps.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_wallaby_maps_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_wallaby_mom0_fetch.py,rar_paper2_wallaby_maps.py} provenance/results/rar_p2_wallaby_frame_1768698/frame.csv | tar xf -
sha256sum provenance/tools/*.py provenance/results/rar_p2_wallaby_frame_1768698/frame.csv revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_maps.py provenance/results/rar_p2_wallaby_frame_1768698/frame.csv maps > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 located.csv manifest.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_MAP_RETRIEVAL_FINISHED > COMPLETE
