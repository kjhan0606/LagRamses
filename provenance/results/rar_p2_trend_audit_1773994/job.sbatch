#!/bin/bash
#SBATCH --job-name=rar-p2-trend-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_trend_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_trend_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_trend_audit.sbatch")
mkdir "$base/rar_p2_trend_audit_$SLURM_JOB_ID"
cd "$base/rar_p2_trend_audit_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$base/rar_p2_wallaby_trends_1773984
ref=$base/rar_p2_wallaby_cross_1773764
for d in "$src" "$ref"; do (cd "$d";test -f COMPLETE;sha256sum --strict --status -c artifacts.sha256);done
sha256sum job.sbatch revision.txt "$src"/{scores.csv,checks.csv} "$ref/mismatch.csv" > inputs.sha256
/home/kjhan/miniconda3/bin/python -B - "$src" "$ref" <<'PY' > audit.txt
import csv,sys,math
from pathlib import Path
def read(p):
    return list(csv.DictReader(p.open()))
src,ref=map(Path,sys.argv[1:])
def key(r):
    return r["input_prior"],r["assumed_prior"],r["truth"]
reference={key(r):r for r in read(ref/"mismatch.csv") if r["method"]=="full" and float(r["log10_c_shift"])==0}
scores=read(src/"scores.csv")
assert len(reference)==12 and len(scores)==216
cases={}
for r in scores:
    case=r["variant"],int(r["reference_width"]),int(r["input_width"])
    assert int(r["draws"])==768 and 0<=int(r["correct"])<=768 and math.isfinite(float(r["median_log_ratio"]))
    block=cases.setdefault(case,{})
    assert key(r) not in block
    block[key(r)]=r
assert len(cases)==18 and all(b.keys()==reference.keys() for b in cases.values())
for k,r in cases["original",0,0].items():
    assert r["correct"]==reference[k]["correct"]
    assert abs(float(r["median_log_ratio"])-float(reference[k]["median_signed_log_ratio"]))<1e-8
print("Reproduced all 12 baseline counts and median log likelihood ratios")
checks=read(src/"checks.csv")
assert len(checks)==144 and min(float(r["min_speed"]) for r in checks)>0
for v in ("original","straight"):
    for w in (0,10,25):
        subset=[r for r in checks if r["variant"]==v and int(r["width"])==w]
        assert len(subset)==24
        print(v,w,"max unsupported",max(float(r["max_unsupported"]) for r in subset),
              "max mean unsupported",max(float(r["mean_unsupported"]) for r in subset))
with open("balanced.csv","x") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow(("variant","reference","input","prior","Q","NFW","balanced"))
    for (v,a,b),block in sorted(cases.items()):
        for prior in sorted({k[0] for k in block}):
            q,h=[int(block[prior,"equal_mixture",name]["correct"]) for name in ("qumond","nfw")]
            writer.writerow((v,a,b,prior,q,h,(q+h)/1536))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch audit.txt balanced.csv > artifacts.sha256
echo DR1_TREND_AUDIT_VERIFIED > COMPLETE
