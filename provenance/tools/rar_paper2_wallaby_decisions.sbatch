#!/bin/bash
#SBATCH --job-name=rar-p2-decisions
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_decisions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_decisions_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_wallaby_decisions.sbatch")
out=$base/rar_p2_wallaby_decisions_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/rar_paper2_wallaby_decisions.py" > decisions.py
src=$base/rar_p2_wallaby_threeway_1778347
(cd "$src";grep -Fxq DR1_THREEWAY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
ln -s "$src"/{scores.npz,confusion.csv} .
sha256sum scores.npz confusion.csv > inputs.sha256
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB decisions.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt decisions.py decisions.csv > artifacts.sha256
echo THREEWAY_DECISIONS_VERIFIED > COMPLETE
