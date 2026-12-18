#!/bin/bash
#SBATCH --job-name=rar-limit-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_budget_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_limit_budget.sbatch")
root=$base/analysis/peak_limit_budget_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
src=$base/runs/peak_eint_replay_1780304
ref=$base/runs/peak_eint_replay_1780226
for d in "$src" "$ref";do
    (cd "$d";sha256sum --strict --status -c inputs.sha256;grep -Fq 'Run completed' rank_0.log)
done
cmp "$src/effective.nml" "$ref/effective.nml"
cmp "$src/ramses_final3d" "$base/builds/peak_limited_1780300/ramses_final3d"
sha256sum "$src"/{inputs.sha256,rank_*.log} "$ref"/{inputs.sha256,rank_*.log} > sources.sha256
git -C "$repo" show "$1:provenance/tools/peak_eint_replay.py" > probe.py
for kind in src ref;do
    mkdir "$kind"
    (cd "$kind"
     ln -s "${!kind}"/rank_*.log .
     ln -s "$base/runs/peak_eint_replay_1779954" shadow
     /home/kjhan/miniconda3/bin/python -IsB ../probe.py 1 limited_pilot > "../$kind.json")
done
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json
from pathlib import Path
out={}
for name in ("src","ref"):
    data=json.loads(Path(name+".json").read_text())
    counts=[sum(data[f"{i}_{stage}"]["negative"] for i in range(10)) for stage in range(6)]
    out[name]=dict(negative=counts,min_sync=min(data[f"{i}_4"]["minimum"] for i in range(10)),
                   max_budget_residual=[max(map(abs,col)) for col in zip(*(r["residual"] for r in data["budgets"]))])
    if name=="ref":
        assert counts[4]==1
        initial=data["0_0"]
    else:
        trial=data["0_0"]
assert initial==trial
print(json.dumps(out,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c sources.sha256
sha256sum revision.txt job.sbatch sources.sha256 probe.py src.json ref.json summary.json > artifacts.sha256
echo LIMIT_BUDGET_MEASURED > COMPLETE
