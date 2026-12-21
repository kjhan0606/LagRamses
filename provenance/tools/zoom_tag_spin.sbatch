#!/bin/bash
#SBATCH --job-name=rar-zoom-tag-spin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_tag_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_tag_spin_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_tag_spin.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/zoom_tag_spin_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
stage(){
    show "results/$1/$2" >"$3"
    show "results/$1/artifacts.sha256" | awk -v src="$2" -v dst="$3" '$2==src {print $1 "  " dst}' >> inputs.sha256
}
parent=zoom_initial_gas_spin_1804517
stage "$parent" spin.json reference.json
stage zoom_trace_gas_mass_1803860 fractions.csv fractions.csv
for target in g434 g451 g470; do
    stage "$parent" "$target.json" "$target.json"
    stage "$parent" "$target-fields.sha256" "$target-fields.sha256"
    stage "$parent" "$target-seed.sha256" "$target-seed.sha256"
    seed=$(/usr/bin/python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["seed"])' "$target.json")
    (cd "$seed"; sha256sum --strict --status -c "$out/$target-seed.sha256"
     awk '$2~/level_012/' "$out/$target-fields.sha256" | sha256sum --strict --status -c -)
done
test "$(wc -l < inputs.sha256)" -eq 11
sha256sum --strict --status -c inputs.sha256
for script in zoom_tag_spin lcdm_g434_trace_density; do show "tools/$script.py" >"$script.py"; done
folders=/gpfs/kjhan/RAR_QUMOND/runs
sha256sum "$folders"/g{434_first_l_1802013,434_first_q_1802014,451_first_l_1801736,451_first_q_1801737,451_first_l_1802605,451_first_q_1802604,470_first_l_1801837,470_first_q_1801838}/ic12/ic_refmap > masks.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_tag_spin.py > moments.json
sha256sum --strict --status -c masks.sha256
sha256sum job.sbatch revision.txt *.py moments.json inputs.sha256 masks.sha256 >artifacts.sha256
echo ZOOM_TAG_SPIN_VERIFIED >COMPLETE
