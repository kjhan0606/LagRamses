#!/bin/bash
#SBATCH --job-name=rar-vgeom-cont
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vgeometry_continuous_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vgeometry_continuous_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vgeometry_continuous.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_vgeometry_continuous_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
source=provenance/results/rar_vtracer_power_1764661/summary.json
previous=provenance/results/rar_vgeometry_1764679/geometry.csv
git -C "$repo" archive "$rev" provenance/tools/{rar_vgeometry_continuous,rar_vgeometry,rar_vtilt,rar_vorder}.py \
    "$source" "$previous" | tar xf -
sha256sum "$source" "$previous" provenance/tools/*.py job.sbatch revision.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/rar_vgeometry_continuous.py "$source" "$previous"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 search.json > artifacts.sha256
printf '%s\n' RAR_VERTICAL_CONTINUOUS_SEARCH_COMPLETE > COMPLETE
