#!/bin/bash
#SBATCH --job-name=rar-limit-summary
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_limit_summary.sbatch")
out=$base/analysis/peak_limit_summary_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
src=$base/runs/peak_parent_lepoch_1780374
ref=$base/runs/peak_parent_lepoch_1780046
grep -Fxq LCDM100_LIMITED_VERIFIED "$src/COMPLETE"
cmp "$src/effective.nml" "$ref/effective.nml"
(cd "$src";sha256sum --strict --status -c artifacts.sha256)
cp "$src"/{limit.json,probe.json} .
cp "$ref/probe.json" control.json
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json
from pathlib import Path
limit, trial, control = [json.loads(Path(f).read_text()) for f in ("limit.json","probe.json","control.json")]
assert len(limit) == len(trial["budgets"]) == len(control["budgets"]) == 28
assert trial["positive_after_kicks"] and not control["positive_after_kicks"]
for step,row in enumerate(limit):
    for stage in range(6):
        record = trial[f"{step}_{stage}"]
        assert record["n"] == 256**3
        assert row["bad"][stage] == record["negative"] and row["minima"][stage] == record["minimum"]
def aggregate(data):
    rows = [data[f"{i}_4"] for i in range(28)]
    return dict(negative=sum(r["negative"] for r in rows), minimum=min(r["minimum"] for r in rows),
                max_abs_residual=[max(map(abs,x)) for x in zip(*(r["residual"] for r in data["budgets"]))])
print(json.dumps(dict(trial=aggregate(trial),control=aggregate(control),cell_updates=28*256**3,
                      changed=sum(r["changed"] for r in limit),face_updates=28*3*256**3,
                      max_fraction=max(r["fraction"] for r in limit),max_cfl=max(r["peak"] for r in limit)),
                 indent=2,allow_nan=False))
PY
sha256sum job.sbatch revision.txt limit.json probe.json control.json summary.json > artifacts.sha256
echo LIMIT_SUMMARY_VERIFIED > COMPLETE
