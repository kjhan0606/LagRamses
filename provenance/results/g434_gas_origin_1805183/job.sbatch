#!/bin/bash
#SBATCH --job-name=rar-gas-origin-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_origin_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_origin_field_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
target=${2:?group}
case "$target" in g434|g451|g470) ;; *) exit 2;; esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_gas_origin_field.sbatch)
out=$base/initial_conditions/${target}_gas_origin_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
prior=results/zoom_gas_origins_1803870/$target
for f in origins.csv.gz summary.json; do show "$prior/$f" >"$f"; done
show "$prior/artifacts.sha256" | awk '$2=="origins.csv.gz" || $2=="summary.json"' >inputs.sha256
test "$(wc -l <inputs.sha256)" -eq 2
sha256sum --strict --status -c inputs.sha256
for s in zoom_gas_origin_field lcdm_g434_trace_density; do show "tools/$s.py" >"$s.py"; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB zoom_gas_origin_field.py "$target" >labels.json
sha256sum {l,q}/ic{8..12}/ic_origin >fields.sha256
sha256sum job.sbatch revision.txt *.py inputs.sha256 fields.sha256 labels.json >artifacts.sha256
echo ZOOM_GAS_ORIGIN_FIELD_VERIFIED >COMPLETE
