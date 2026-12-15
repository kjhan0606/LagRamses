#!/bin/bash
#SBATCH --job-name=rar-pilot-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_pilot_mesh_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_pilot_mesh.sbatch")
parent=$base/analysis/ddo154_force_grid_1753354
(cd "$parent";grep -Fxq DDO154_REFERENCE_GRID_COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
root=$base/analysis/rar_pilot_mesh_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$parent"/{ring_fields.json,bends.json,inputs/halo.json} .
for name in ngc2403_table2_1751183/mesh_0.{5,7}.json ngc2403_external_halo_1324385/halo.csv; do
    git -C "$repo" show "$1:provenance/results/$name" > "${name##*/}"
done
cmp bends.json <(git -C "$repo" show "$1:provenance/results/ddo154_force_grid_1749719/bends.json")
for name in rar_pilot_mesh ngc2403_external_halo ngc2403_cpu512_radial_holdout; do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
echo "$1" > revision.txt
cp "$0" job.sbatch
sha256sum *.csv *.json *.py job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$root/mpl"
/home/kjhan/miniconda3/bin/python -B rar_pilot_mesh.py > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json terms.csv inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
