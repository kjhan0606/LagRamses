#!/bin/bash
#SBATCH --job-name=rar-zoom-energy
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_energy_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_energy_gate_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
level=${2:?13 or 14}
id=${3:?source job}
runner=provenance/tools/peak_zoom_energy_gate.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
[[ $id =~ ^[0-9]+$ ]]
case "$level" in
    13) src=$base/runs/peak_cut13_lcdm_$id; marker=CUT13_LCDM_SEGMENT_VERIFIED ;;
    14) src=$base/runs/peak_zoom_lepoch_$id; marker=LCDM_ZOOM_SEGMENT_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_zoom_energy_gate_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
grep -Fxq "$marker" "$src/COMPLETE"
grep -E '  (rank_[0-7]\.log|summary\.json|effective\.nml)$' "$src/artifacts.sha256" > parent.sha256
test "$(wc -l < parent.sha256)" -eq 10
(cd "$src"; sha256sum --strict --status -c "$out/parent.sha256")
git -C "$repo" show "$rev:provenance/tools/peak_eint_gate.py" > peak_eint_gate.py
echo "$rev" > revision.txt
echo "$src" > parent.txt
module purge
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB - "$src" <<'PYTHON'
import json
from pathlib import Path
import sys
from peak_eint_gate import reject_negative_internal_energy

src = Path(sys.argv[1])
logs = [(src / f"rank_{i}.log").read_text() for i in range(8)]
hits = [i for i, text in enumerate(logs) if "godunov+sync lev=" in text]
Path("report.json").write_text(json.dumps({"ranks": 8, "ranks_with_alerts": hits,
    "scope": "Recorded Godunov/synchronization alerts only. Other stages remain unverified."}, indent=2) + "\n")
reject_negative_internal_energy(logs)
PYTHON
sha256sum revision.txt parent.txt parent.sha256 peak_eint_gate.py report.json > artifacts.sha256
echo NO_RECORDED_PRECOOLING_NEGATIVE > COMPLETE
