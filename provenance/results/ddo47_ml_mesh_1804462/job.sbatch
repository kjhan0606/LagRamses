#!/bin/bash
#SBATCH --job-name=d47-ml-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ml_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ml_mesh_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?source revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo47_ml_mesh.sbatch)
out=$base/ddo47_ml_mesh_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
data=/home/kjhan/BackUP/rar/data/littlethings/ddo47
show results/ddo47_inputs/maps.sha256 | sed "s|  |  $data/|" >inputs.sha256
for i in 0 1; do
    dir=results/ddo47_outer_1756508/$i
    show "$dir/products/rings.csv" > "field_$i.csv"
    show "$dir/artifacts.sha256" | awk -v dest="field_$i.csv" '$2=="products/rings.csv" {print $1 "  " dest}' >>inputs.sha256
done
test "$(wc -l < inputs.sha256)" -eq 4
sha256sum --strict --status -c inputs.sha256
src=$(mktemp -d)
trap 'rm -rf -- "$src"' EXIT
git -C "$repo" archive "$rev" provenance/tools | tar -xf - -C "$src"
tools=$src/provenance/tools
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$src/mpl"
py=/home/kjhan/miniconda3/bin/python
for i in 0 1; do
    srun env -u LD_LIBRARY_PATH "$py" -B "$tools/ddo47_outer.py" "$data" "fine_$i" "$i" --fine-stellar-masses
done
srun /usr/bin/python3 -B "$tools/ddo47_ml_mesh.py"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 field_*.csv fine_*/*.csv ring_envelope.csv radial_change.csv >artifacts.sha256
echo DDO47_ML_MESH_COMPLETE >COMPLETE
