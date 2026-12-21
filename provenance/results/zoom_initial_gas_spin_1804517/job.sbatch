#!/bin/bash
#SBATCH --job-name=rar-initial-gas-j
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_initial_gas_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_initial_gas_spin_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_initial_gas_spin.sbatch)
out=$base/analysis/zoom_initial_gas_spin_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for script in zoom_initial_gas_spin lcdm_g434_trace_density; do show "tools/$script.py" >"$script.py"; done
for pair in g434:1802012 g451:1802002 g470:1802003; do
    target=${pair%:*}
    trial=results/${target}_trace_ic_models_${pair#*:}
    show "$trial/report.json" >"$target.json"
    show "$trial/artifacts.sha256" | awk -v dst="$target.json" '$2=="report.json" {print $1 "  " dst}' >>reports.sha256
    seed=$(/usr/bin/python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["seed"])' "$target.json")
    show "$trial/seed.sha256" >"$target-seed.sha256"
    show "$trial/fields.sha256" >"$target-fields.sha256"
    (cd "$seed"; sha256sum --strict --status -c "$out/$target-seed.sha256" "$out/$target-fields.sha256")
done
test "$(wc -l <reports.sha256)" -eq 3
sha256sum --strict --status -c reports.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_initial_gas_spin.py g434.json g451.json g470.json >spin.json
sha256sum revision.txt job.sbatch *.py *.json reports.sha256 *-seed.sha256 *-fields.sha256 >artifacts.sha256
echo INITIAL_GAS_SPIN_VERIFIED > COMPLETE
