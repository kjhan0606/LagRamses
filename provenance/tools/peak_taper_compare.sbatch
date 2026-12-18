#!/bin/bash
#SBATCH --job-name=rar-taper-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_taper_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_taper_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/peak_taper_response_1774412
(cd "$src";grep -Fxq TAPER_RESPONSE_MEASURED COMPLETE;sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_taper_compare.sbatch")
out=$base/peak_taper_compare_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_taper_compare.py" > compare.py
ln -s "$src"/{sharp,local}.npz .
sha256sum sharp.npz local.npz compare.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB compare.py > measures.txt
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 measures.txt > artifacts.sha256
echo TAPER_PAIRED > COMPLETE
