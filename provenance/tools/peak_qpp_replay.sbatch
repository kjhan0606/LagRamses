#!/bin/bash
#SBATCH --job-name=rar-qpp-replay
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_replay_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_replay.sbatch")
root=$base/analysis/peak_qpp_replay_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
for file in peak_dual_mask peak_qpp_start lcdm_peak_l13_gate lcdm_g434_metal_layout lcdm_g434_metal_pair;do
    git -C "$repo" show "$rev:provenance/tools/$file.py" > "$file.py"
done
for file in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$file.py" > "$file.py"
done
q=$base/runs/astra_peak_dual_reference_1781562
l=$base/runs/peak_ledger_run_1781289
grep -Fxq REFERENCE_DUAL_MASK_STEP_VERIFIED "$q/COMPLETE"
grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' "$l/COMPLETE"
cp "$q"/{masks.json,registration.json,rank_0.log} .
cp "$q"/summary.json reference.json
cp "$l"/{run.log,base_summary.json,tree_summary.json,summary.json} .
cp "$base"/analysis/peak_reference_mask_1781526/summary.json tags.json
cp "$base"/analysis/peak_mesh_budget_1775787/budget.json capacity.json
cp "$base"/initial_conditions/peak_reference_zoom_1781057/summary.json site.json
sha256sum *.py job.sbatch revision.txt *.log *.json > inputs.sha256
"$py" -sB peak_dual_mask.py registered qumond > qcheck.json
"$py" -sB - <<'PY'
import json
from pathlib import Path
from peak_qpp_start import check, read
expected,actual=read("reference"),read("qcheck")
assert all(actual[k]==v for k,v in expected.items())
Path("tag_mass.json").write_text(json.dumps(dict(lcdm_fraction_of_total=read("tags")["lcdm_predicted_tag"])))
report=check("l")
assert report["site"]=="l_PP" and abs(report["aexp"]-actual["final_a"])<1.e-14
Path("lcheck.json").write_text(json.dumps(report,indent=2)+"\n")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 qcheck.json lcheck.json > artifacts.sha256
echo QPP_AUDIT_REPLAY_OK > COMPLETE
