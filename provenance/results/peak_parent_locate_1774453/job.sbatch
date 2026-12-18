#!/bin/bash
#SBATCH --job-name=rar-locate100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_locate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_locate_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/peak_parent_flux_replay_b1774224
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_parent_locate.sbatch")
out=$base/analysis/peak_parent_locate_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
(cd "$src";sha256sum -c --strict --status inputs.sha256)
ln -s "$src/ic8" .
grep -m1 '^RAR_QUMOND_FLUX_V1 0 1 0 ' "$src/rank_12.log" > initial.txt
git -C "$repo" show "$1:provenance/tools/peak_parent_locate.py" > locate.py
sha256sum locate.py initial.txt ic8/ic_{deltab,velbx,velby,velbz} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB locate.py > measures.txt
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 measures.txt initial.txt site.json > artifacts.sha256
echo SITE_VERIFIED > COMPLETE
