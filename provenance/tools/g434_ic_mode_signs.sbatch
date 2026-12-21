#!/bin/bash
#SBATCH --job-name=rar-g434-ic-mode-sign
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_ic_modes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_ic_modes_%j.err
set -Eeuo pipefail
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
seed=/gpfs/kjhan/RAR_QUMOND/initial_conditions/g434_seed_pair_1802010
out=/gpfs/kjhan/RAR_QUMOND/analysis/g434_ic_modes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
rev=$1
echo "$rev" >revision.txt
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_ic_mode_signs.sbatch")
cp "$0" job.sbatch
for name in g434_ic_mode_signs lcdm_g434_trace_density; do git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"; done
grep -Fxq G434_SHARED_NOISE_Z99_PAIR_VERIFIED "$seed/COMPLETE"
(cd "$seed"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
awk '$2 ~ /^[lq]\/ics\/level_008\/ic_(deltab|velb[xyz])$/' "$seed/fields.sha256" >fields.sha256
test "$(wc -l < fields.sha256)" -eq 8
(cd "$seed"; sha256sum --strict --status -c "$out/fields.sha256")
/home/kjhan/miniconda3/bin/python -sB g434_ic_mode_signs.py "$seed" >shells.csv
sha256sum *.py job.sbatch revision.txt fields.sha256 shells.csv >artifacts.sha256
echo G434_IC_MODE_SIGNS_MEASURED >COMPLETE
