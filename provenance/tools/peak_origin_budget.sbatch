#!/bin/bash
#SBATCH --job-name=rar-origin-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/origin_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/origin_budget_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
src=provenance/tools
res=provenance/results
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/origin_budget_${SLURM_JOB_ID:?}
rev=${1:?Supply source revision}
mode=${2:?baseline or tagged}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/peak_origin_budget.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" "$src"/peak_origin_budget.py \
  "$res"/peak_ellipsoid_fields_1800634/summary.json "$res"/peak_z9_peaks_1798823/catalogue.npz \
  "$res"/peak_z9_supply_1797755/summary.json | tar -xf -
sha256sum "$src"/*.py "$res"/*/* > inputs.sha256
args=()
extra=()
case "$mode" in
baseline) ;;
tagged)
 parent=$base/analysis/peak_origin_overlap_1798876
 grep -Fxq 'Z9_OVERLAP_VERIFIED final' "$parent/COMPLETE"
 (cd "$parent"; sha256sum -c --status artifacts.sha256)
 for b in q l; do
   old="$parent/$b"
   grep -Fxq "Z9_ORIGIN_VERIFIED $b" "$old/COMPLETE"
   # Check only the small per-parent records consumed here against their manifest.
   (cd "$old"; awk '$2=="summary.json" || $2=="origin.json" || $2=="epoch.json"' artifacts.sha256 > "$out/$b.parent.sha256"
    test "$(wc -l < "$out/$b.parent.sha256")" = 3
    sha256sum -c --status "$out/$b.parent.sha256")
   mkdir "$b"
   cp "$old"/{summary,origin,epoch}.json "$b/"
   (cd "$b"; sha256sum -c --status ../"$b.parent.sha256")
   sha256sum "$b"/*.json >> inputs.sha256
 done
 args+=(--tagged)
 extra+=(tracer.csv)
 ;;
*) exit 2;;
esac
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src/peak_origin_budget.py" "$res" "${args[@]}"
sha256sum -c --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 capacity.csv mass_elements.csv "${extra[@]}" > artifacts.sha256
echo "$mode" > COMPLETE
