#!/bin/bash
#SBATCH --job-name=rar-vgeometry
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vgeometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vgeometry_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(pwd)" = "$repo"
cmp "$0" <(git show "$rev:provenance/tools/rar_vgeometry.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 134217728
out=$base/analysis/rar_vgeometry_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
source=provenance/results/rar_vtracer_power_1764661/summary.json
git -C "$repo" archive "$rev" provenance/tools/{rar_vgeometry,rar_vtilt,rar_vorder}.py "$source" | tar xf -
sha256sum "$source" provenance/tools/*.py job.sbatch revision.txt > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/rar_vgeometry.py "$source"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 geometry.csv > artifacts.sha256
echo RAR_VERTICAL_GEOMETRY_GRID_VERIFIED > COMPLETE
