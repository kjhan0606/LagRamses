#!/bin/bash
#SBATCH --job-name=rar-ledger-stats
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_summary_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ledger_summary.sbatch")
out=$base/analysis/peak_ledger_summary_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
case "${3:-pilot}" in
pilot)
    ln -s "$base/analysis/peak_ledger_recheck_${2:?}" run
    grep -Fxq APPLIED_LEDGER_VERIFIED run/COMPLETE;;
reference)
    ln -s "$base/runs/peak_ledger_run_${2:?}" run
    grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' run/COMPLETE
    (cd run;sha256sum --strict --status -c calibrated.sha256 inputs.sha256);;
*) exit 2;;
esac
(cd run;sha256sum --strict --status -c artifacts.sha256 ledger.sha256)
sha256sum run/{artifacts.sha256,ledger.sha256,COMPLETE} > sources.sha256
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json, math, re
from pathlib import Path
log=Path("run/run.log").read_text()
ledger=json.loads(Path("run/ledger.json").read_text())
grids=json.loads(Path("run/summary.json").read_text())["initial_grids"]
entries={}
counts={}
minima=[math.inf]*6
for line in log.splitlines():
    if line.startswith("AMR_LEDGER "):
        _,cpu,level,n,*rest=line.split()
        counts[cpu,level]=int(n)
    if not line.startswith("PEAK_EINT_STAGE "):
        continue
    _,cpu,step,level,stage,n,bad,worst,low,loss=line.split()
    key=(cpu,level,int(stage))
    assert key not in entries and step=="0" and int(bad)==0 and float(loss)==0
    assert math.isfinite(float(low)) and float(low)>0
    entries[key]=int(n)
    minima[int(stage)]=min(minima[int(stage)],float(low))
assert entries=={(cpu,level,s):n for (cpu,level),n in counts.items() for s in range(6)}
assert len(entries)==336
cooling=re.findall(r"\[RAR_COOLING_LEVEL\] level=(\d+) .*?leaf_updates=(\d+) .*?nonfinite_cells=(\d+)",log)
assert len(cooling)==7 and {l for l,n,b in cooling}==set(grids)
for lev,n,bad in cooling:
    assert int(bad)==0
    assert int(n)==sum(counts[str(r),lev] for r in range(1,9))==8*grids[lev]-grids.get(str(int(lev)+1),0)
levels=ledger["levels"].values()
print(json.dumps(dict(leaves=sum(counts.values()),min_internal=minima,subfaces=ledger["faces"],
    changed_evaluations=ledger["changed_evaluations"],remote=sum(x["remote"] for x in levels),
    owners=sum(x["owners"] for x in levels),max_scaled_error=max(x["max_scaled_error"] for x in levels)),
    indent=2,allow_nan=False))
PY
sha256sum job.sbatch revision.txt sources.sha256 summary.json > artifacts.sha256
echo LEDGER_SUMMARY_VERIFIED > COMPLETE
