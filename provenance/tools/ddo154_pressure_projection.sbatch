#!/bin/bash
#SBATCH --job-name=rar-pressure-proj
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_projection_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo154_pressure_projection.sbatch")
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
root=$base/analysis/ddo154_pressure_projection_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
for path in results/rar_pilot_mesh_1753368/terms.csv results/ddo154_force_grid_1749741/profile.json tools/ddo154_pressure_projection.py; do
    git -C "$repo" show "$1:provenance/$path" > "${path##*/}"
done
sha256sum terms.csv profile.json *.py job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B ddo154_pressure_projection.py > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json projection.csv inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
