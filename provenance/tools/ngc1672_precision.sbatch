#!/bin/bash
#SBATCH --job-name=rar-1672-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_precision_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_precision_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_precision.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in provenance/tools/ngc1672_precision.py provenance/results/ngc1672_continuous_1777350/{bounds.csv,summary.json,artifacts.sha256};do
 git -C "$repo" show "$1:$p" > "${p##*/}"
done
# The archive summary and table must be byte-identical to the verified output.
src=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_continuous_1777350
(cd "$src"; grep -Fxq NGC1672_CONTINUOUS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cmp bounds.csv "$src/bounds.csv"
cmp summary.json "$src/summary.json"
mv summary.json input_summary.json
mv artifacts.sha256 source_artifacts.sha256
sha256sum ngc1672_precision.py bounds.csv input_summary.json source_artifacts.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB ngc1672_precision.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo NGC1672_PRECISION_VERIFIED > COMPLETE
