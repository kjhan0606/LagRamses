#!/bin/bash
#SBATCH --job-name=rar-heat-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_contrast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_contrast_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_heat_contrast.sbatch")
out=$base/peak_heat_contrast_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for m in q n;do
    if [[ $m == q ]];then id=$2;else id=$3;fi
    [[ $id =~ ^[0-9]+$ ]]
    src=$base/peak_heat_volume_$id
    (cd "$src";grep -Fxq "L14_HEAT_VOLUME $m" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$src/summary.json" "$m.json"
    echo "$src" >> sources.txt
done
git -C "$repo" show "$rev:provenance/results/peak_heat_volume_1776430/summary.json" > baseline.json
sha256sum *.json job.sbatch *.txt > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' > contrast.json
from decimal import Decimal as D
import json
def load(path):
    with open(path+'.json') as f:
        return json.load(f)
base,q,n=map(load,['baseline','q','n'])
report={}
for level in map(str,range(8,15)):
    assert all(t['base'][level]==base[m][level] for m,t in [('q',q),('n',n)])
    a,b,c,d=[t[mode][level] for mode in ('base','tight') for t in (q,n)]
    assert len({v['leaves'] for v in (a,b,c,d)})==1
    old=D(a['heat'])-D(b['heat'])
    new=D(c['heat'])-D(d['heat'])
    assert old==D(base['q_minus_n'][level]['delta'])
    bound=sum(D(v['print_error']) for v in (a,b,c,d))
    report[level]=dict(original=old,replay=new,change=new-old,decimal_bound=bound,
        change_above_print=abs(new-old)>bound,sign_preserved=old*new>0,
        relative_change=(new-old)/old if old else None)
print(json.dumps(report,default=str,indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 *.json *.txt job.sbatch > artifacts.sha256
echo HEAT_CONTRAST_VERIFIED > COMPLETE
