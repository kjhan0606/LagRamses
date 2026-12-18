#!/bin/bash
#SBATCH --job-name=rar-work-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_work_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_work_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_work_audit.sbatch")
root=$base/analysis/peak_work_audit_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
src=$base/runs/peak_parent_lepoch_1780046
(cd "$src";sha256sum --strict --status -c inputs.sha256;grep -Fq 'Run completed' rank_0.log)
cmp "$src/effective.nml" "$base/runs/peak_parent_lepoch_1775998/effective.nml"
cmp "$src/ramses_final3d" "$base/builds/peak_eint_stage_1779989/ramses_final3d"
sha256sum "$src"/{inputs.sha256,rank_*.log,probe.py} > sources.sha256
cp "$src"/{rank_*.log,probe.py} .
ln -s "$base/runs/peak_eint_replay_1779954" shadow
/home/kjhan/miniconda3/bin/python -IsB probe.py 1 work_epoch > probe.json
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json
from pathlib import Path
data=json.loads(Path("probe.json").read_text())
report={"parent":1780046,"admitted":False,"positive":data["positive_after_kicks"]}
for stage in range(6):
    series=[data[f"{i}_{stage}"] for i in range(28)]
    counts=[r["negative"] for r in series]
    report[str(stage)]=dict(counts=counts,total=sum(counts),fraction=sum(counts)/(28*256**3),
         first_zero_based=next((i for i,n in enumerate(counts) if n),None),
         minimum=min(r["minimum"] for r in series),summed_deficit=sum(r["deficit"] for r in series))
report["max_budget_residual"]=[max(abs(x) for x in col) for col in zip(*(r["residual"] for r in data["budgets"]))]
print(json.dumps(report,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c sources.sha256
sha256sum revision.txt job.sbatch sources.sha256 probe.py probe.json summary.json > artifacts.sha256
echo WORK_LOG_AUDIT_ONLY > COMPLETE
