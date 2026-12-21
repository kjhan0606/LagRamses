#!/bin/bash
#SBATCH --job-name=rar-gas-origin-ids
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_ids_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_gas_ids_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
group=$2
case $group in
g434) id=1802010;; g451) id=1801685;; g470) id=1801818;;
g1059) id=1802278;; g487) id=1802632;; g503) id=1802633;; *) exit 2;;
esac
targets=$base/analysis/target_overlap_1801612
seed=$base/initial_conditions/${group}_seed_pair_$id
out=$base/analysis/${group}_gas_origins_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_gas_origin_ids.sbatch")
for p in zoom_gas_origin_ids lcdm_g434_trace_density; do git -C "$repo" show "$rev:provenance/tools/$p.py" >"$p.py"; done
(cd "$targets"; grep -Fxq PARENT_TARGET_OVERLAP_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$seed"; grep -Fxq "${group^^}_SHARED_NOISE_Z99_PAIR_VERIFIED" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 awk '$2 ~ /^[lq]\/ics\/level_012\/ic_(refmap|deltab)$/' fields.sha256 >"$out/maps.sha256"
 test "$(wc -l <"$out/maps.sha256")" = 4; sha256sum --strict --status -c "$out/maps.sha256")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_gas_origin_ids.py "$targets" "$seed" "$group" >summary.json
sha256sum "$seed"/{points.txt,regions.json,artifacts.sha256} "$targets"/{inputs,artifacts}.sha256 >inputs.sha256
sha256sum *.py inputs.sha256 job.sbatch maps.sha256 revision.txt origins.csv.gz summary.json >artifacts.sha256
echo "$group GAS_ORIGINS_VERIFIED" >COMPLETE
