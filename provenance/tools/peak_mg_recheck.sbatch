#!/bin/bash
#SBATCH --job-name=rar-mg-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mg_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mg_recheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mg_recheck.sbatch")
out=$base/analysis/peak_mg_recheck_$SLURM_JOB_ID
mkdir "$out";cd "$out"
src=$base/runs/peak_ledger_run_1781318
(cd "$src";grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' COMPLETE;sha256sum --strict --status -c artifacts.sha256 ledger.sha256 inputs.sha256)
cmp "$src/ramses_final3d" "$base/builds/peak_mg_1781313/ramses_final3d"
cmp "$src/calibrated.sha256" "$base/runs/peak_ledger_run_1781289/calibrated.sha256"
cmp <(grep -E 'Level +14 has' "$src/run.log") <(grep -E 'Level +14 has' "$base/runs/peak_ledger_run_1781289/run.log")
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{summary.json,run.log,output_policy.txt,inputs.sha256,effective.nml,ledger.json} .
cp "$src/artifacts.sha256" original.sha256
grep -E "  (summary.json|run.log|output_policy.txt|inputs.sha256|effective.nml|ledger.json)$" original.sha256 > copied.sha256
test "$(wc -l < copied.sha256)" = 6
sha256sum --strict --status -c copied.sha256
git -C "$repo" show "$rev:provenance/tools/peak_mg_check.py" > check.py
/home/kjhan/miniconda3/bin/python -IsB check.py > force.json
sha256sum job.sbatch revision.txt summary.json run.log output_policy.txt inputs.sha256 effective.nml ledger.json original.sha256 copied.sha256 check.py force.json > artifacts.sha256
echo MG_FORCE_MEASURED > COMPLETE
