#!/bin/bash
#SBATCH --job-name=rar-1672-warphalo
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_halo_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_halo_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/ngc1672_warp_halo_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_warp_halo.sbatch")
git -C "$repo" archive "$1" provenance/tools | tar xf -
cp "$0" job.sbatch
echo "$1" > revision.txt
for pair in positive:1777686 negative:1777687 plus075:1777769 plus100:1777770 candidate:1777832;do
 name=${pair%:*};id=${pair#*:};src=$base/ngc1672_warp_field_$id
 (cd "$src";grep -Fxq NGC1672_WARP_FIELD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
 cp "$src/forces.csv" "$name.csv"
done
src=$base/ngc1672_outer_gas_1777303
(cd "$src";grep -Fxq NGC1672_OUTER_GAS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src/forces_768_192.csv" baseline.csv
src=$base/ngc1672_continuous_1777358
(cd "$src";grep -Fxq NGC1672_CONTINUOUS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$src/summary.json" continuous.json
cp "$src/bounds.csv" continuous_bounds.csv
sha256sum job.sbatch revision.txt *.csv continuous.json provenance/tools/{ngc1672_warp_halo,ngc1672_halo_bounds,ngc2403_external_halo}.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB provenance/tools/ngc1672_warp_halo.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo NGC1672_WARP_HALO_VERIFIED > COMPLETE
