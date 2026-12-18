#!/bin/bash
#SBATCH --job-name=rar-flux-mix
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flux_mix_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flux_mix_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_flux_mix.sbatch")
src=$base/analysis/peak_parent_flux_report_1774253
(cd "$src";grep -Fxq FLUX_EVENT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/peak_flux_mix_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{rank_12.log,flux.json} .
git -C "$repo" show "$rev:provenance/tools/peak_flux_mix.py" > mix.py
sha256sum mix.py rank_12.log flux.json > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB mix.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 summary.json > artifacts.sha256
echo LOCAL_FLUX_MIX_VERIFIED > COMPLETE
