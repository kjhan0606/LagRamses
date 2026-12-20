#!/bin/bash
#SBATCH --job-name=rar-l9-log
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l9_log_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l9_log_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l9_log.sbatch")
old=$base/runs/peak_parent_z9_1795166
out=$base/analysis/peak_l9_log_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Failed run diagnostic only. No new snapshots. Cannot certify 1795166.' >policy.txt
(cd "$old"; test -f FAILED;test ! -e COMPLETE
 echo '5082f96a4dedb3d1003a124be39986d76e3d3fcdfd4b774a04910064e78525cd  inputs.sha256'|sha256sum -c -
 sha256sum --strict --status -c inputs.sha256)
ln -s "$old"/{rank_*.log,ic8,provenance,tests,selection.json,peak_parent_epoch.py,output_00001} .
sha256sum job.sbatch revision.txt policy.txt rank_*.log selection.json peak_parent_epoch.py output_00001/data_00001.h5 "$old/inputs.sha256" >inputs.sha256
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
count=$(grep -c '^PEAK_WORK ' rank_0.log)
"$py" -IsB provenance/tools/peak_limit_check.py "$count" >limit.json
"$py" -sB provenance/tools/peak_parent_lstep.py 0.10003091600664463 >lcdm_summary.json
"$py" -sB peak_parent_epoch.py l parent9 >endpoint.json
"$py" -IsB - "$count" >summary.json <<'PY'
import json,sys,math,re
from pathlib import Path
s=json.load(open('endpoint.json'))
assert s['steps']==int(sys.argv[1]) and s['leaves']==256**3 and len(s['sites_xyz'])==54
records=re.split(r'RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+', Path('rank_0.log').read_text())
parts=[[float(row.split()[-1]) for row in Path(f'rank_{r}.log').read_text().splitlines()
        if row.startswith("PEAK_WORK ")] for r in range(8)]
assert all(len(a)==s["steps"] for a in parts)
res=[]
for i,w in enumerate(zip(*parts)):
    a,b=[float(records[k+8*i].split()[7]) for k in (2,4)]
    res.append(abs(b-a-math.fsum(w)/256**3))
assert all(map(math.isfinite,res)) and max(res)>=1e-21
print(json.dumps(dict(certified=False,steps=s['steps'],aexp=s['aexp'],max_abs=max(res),
                      failed_steps=[i for i,x in enumerate(res) if x>=1e-21]),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 summary.json lcdm_summary.json >artifacts.sha256
echo FAILED_PARENT_DIAGNOSIS_ONLY >COMPLETE
