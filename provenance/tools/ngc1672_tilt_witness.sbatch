#!/bin/bash
#SBATCH --job-name=rar-1672-witness
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_tilt_witness_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_tilt_witness_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_continuous_1777358
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_tilt_witness_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_tilt_witness.sbatch")
git -C "$repo" show "$1:provenance/tools/ngc1672_tilt_witness.py" > witness.py
(cd "$src";grep -Fxq NGC1672_CONTINUOUS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src"/{bounds.csv,artifacts.sha256} .
mv artifacts.sha256 source_artifacts.sha256
cp "$0" job.sbatch
echo "$1" > revision.txt
sha256sum witness.py bounds.csv source_artifacts.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB witness.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo NGC1672_TILT_WITNESS_VERIFIED > COMPLETE
