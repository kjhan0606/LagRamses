#!/bin/bash
#SBATCH --job-name=rar-dwarf-timeout-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_checkpoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_checkpoint_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
mode=${2:?fixture or production}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_timeout_checkpoint.sbatch")
case $mode in
  fixture) job=1756863; parent=$base/runs/dwarf_z0_1756863; extra=(--fixture) ;;
  production) job=1774170; parent=$base/runs/dwarf_z0_resume_1774170; extra=() ;;
  *) exit 2 ;;
esac
out=$base/analysis/dwarf_timeout_checkpoint_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for name in dwarf_timeout_checkpoint rar_dwarf_checkpoint; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
state=$(sacct -X -nP -j "$job" -o JobIDRaw,State | awk -F'|' -v id="$job" '$1==id {print $2}')
printf '%s\n' "$state" > parent_state.txt
printf '%s\n' 'Read-only terminal checkpoint inspection. No new snapshots, backups, restart or particle evolution.' > output_policy.txt
if [[ $mode == production && $state == COMPLETED ]]; then
    grep -Fxq DWARF_Z0_RESUME_VERIFIED "$parent/COMPLETE"
    printf '%s\n' 'Parent reached verified z=0; timeout inspection not needed.' > result.txt
    sha256sum job.sbatch revision.txt parent_state.txt output_policy.txt result.txt > artifacts.sha256
    echo DWARF_PARENT_COMPLETED_NO_TIMEOUT > COMPLETE
    exit 0
fi
test "$state" = TIMEOUT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB dwarf_timeout_checkpoint.py "$parent" "$job" "${extra[@]}" > inspection.json
if [[ $mode == fixture ]]; then
  env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$base/runs/dwarf_route_gate_1774122/checkpoint.json" <<'PY'
import json,sys
got=json.load(open('inspection.json'))
reference=json.load(open(sys.argv[1]))
assert all(got[key] == value for key,value in reference.items())
assert got['data_sha256'] == '6617885fdd0c91b74c447a34a19f380a45c74c690dcac97c992669eeffe85184'
PY
fi
sha256sum job.sbatch revision.txt parent_state.txt output_policy.txt *.py > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 inspection.json > artifacts.sha256
echo DWARF_TIMEOUT_CHECKPOINT_INVENTORY_VERIFIED > COMPLETE
