#!/bin/bash
#SBATCH --job-name=d47-end-ranges
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_end_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_end_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
mkdir "$base/ddo47_endpoint_ranges_$SLURM_JOB_ID"
cd "$base/ddo47_endpoint_ranges_$SLURM_JOB_ID"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo47_endpoint_ranges.sbatch)
cp "$0" job.sbatch
echo "$rev" > revision.txt
for n in ddo47_fixed_halo_mesh ddo47_endpoint_ranges; do show "tools/$n.py" >"$n.py"; done
for i in {0..5}; do show "results/ddo47_outer_1756508/$i/products/rings.csv" >"central_$i.csv"; done
parent=$base/ddo47_ml_mesh_1804462
grep -Fxq DDO47_ML_MESH_COMPLETE "$parent/COMPLETE"
(cd "$parent"; sha256sum --strict --status -c artifacts.sha256)
for i in 0 1; do cp "$parent/fine_$i/rings.csv" "central_fine_$i.csv"; done
show results/ddo47_wide_1756630/products/rings.csv >wide.csv
sha256sum central*.csv wide.csv >inputs.sha256
python3 -B ddo47_endpoint_ranges.py
sha256sum --strict --status -c inputs.sha256
sha256sum *.py job.sbatch revision.txt inputs.sha256 ranges.csv increments.csv >artifacts.sha256
echo DDO47_ENDPOINT_RANGES_VERIFIED >COMPLETE
