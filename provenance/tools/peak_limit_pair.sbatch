#!/bin/bash
#SBATCH --job-name=rar-limit-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_limit_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_limit_pair.sbatch")
out=$base/analysis/peak_limit_pair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for j in 1780374 1780511;do
    src=$base/runs/peak_parent_lepoch_$j
    (cd "$src";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$src"/{limit.json,probe.json,summary.json,artifacts.sha256,COMPLETE} >> sources.sha256
    ln -s "$src" "$j"
done
cmp 1780374/ramses_final3d 1780511/ramses_final3d
cmp <(sed 's/^ aexp_step_limit=0.0125$/ aexp_step_limit=0.025/' 1780511/effective.nml) 1780374/effective.nml
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json
from pathlib import Path
out={}
for job,n in (("1780374",28),("1780511",56)):
    lim,trial,summary=[json.loads(Path(job,f+".json").read_text()) for f in ("limit","probe","summary")]
    assert trial["positive_after_kicks"] and len(lim)==len(trial["budgets"])==summary["steps"]==n
    assert abs(summary["aexp"]-.02000715729523397)<1e-14
    for i,row in enumerate(lim):
        assert row["unbalanced_words"]==0
        for stage in range(6):
            stats=trial[f"{i}_{stage}"]
            assert stats["n"]==256**3 and stats["negative"]==row["bad"][stage]
            assert stats["minimum"]==row["minima"][stage]
    total=n*3*256**3
    changes=sum(row["changed"] for row in lim)
    out[job]=dict(steps=n,changed=changes,faces=total,fraction=changes/total,
                  peak_cfl=max(row["peak"] for row in lim),min_precooling=min(row["minima"][4] for row in lim),
                  max_residual=[max(map(abs,x)) for x in zip(*(r["residual"] for r in trial["budgets"]),strict=True)])
print(json.dumps(out,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c sources.sha256
sha256sum revision.txt job.sbatch sources.sha256 summary.json > artifacts.sha256
echo LIMIT_PAIR_VERIFIED > COMPLETE
