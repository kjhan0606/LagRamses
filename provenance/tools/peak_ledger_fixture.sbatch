#!/bin/bash
#SBATCH --job-name=rar-ledger-fixture
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_fixture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_fixture_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_ledger_fixture.sbatch")
out=$base/analysis/peak_ledger_fixture_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_ledger_check.py" > peak_ledger_check.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - > checks.txt <<'PY'
import numpy as np
from peak_ledger_check import sent, owner, audit
f = np.zeros(12, sent)
c = np.zeros(2, owner)
c["xyz"] = [[12, 9, 45], [17, 3, 7]]
c["state"] = np.arange(1,37).reshape(2,18)
c["count"] = [8,4]
c["scale"] = 1
f["face"] = np.repeat([1,4,6],4)
for name in ("xyz","state"):
    f[name] = c[name][np.repeat([0,1,0],4)]
f["flux"] = np.arange(1,217).reshape(12,18)
c["residual"][0] = (f["flux"][8:].sum(axis=0)-f["flux"][:4].sum(axis=0))/8
c["residual"][1] = f["flux"][4:8].sum(axis=0)/8
def write(x,y):
    for r in range(8):
        x[r::8].tofile(f"sent.14.{r+1:02}")
        y[r::8].tofile(f"owner.13.{r+1:02}")
write(f,c)
ok=audit(14)
assert ok["max_scaled_error"]==0 and ok["owners"]==2 and ok["remote"]==10
print(ok)
for key in ("sign","address","missing","state","component","duplicate","weight"):
    x,y=f.copy(),c.copy()
    if key=="sign": x["face"][:4]=2
    if key=="address": x["xyz"][0,0]+=1
    if key=="missing": x=x[:-1]
    if key=="state": x["state"][0,-1]+=1
    if key=="component": y["residual"][1,-1]+=0.01
    if key=="duplicate": y["xyz"][1]=y["xyz"][0]
    if key=="weight": y["residual"]*=2
    write(x,y)
    try:
        audit(14)
    except (AssertionError,IndexError):
        print("rejected",key)
    else:
        raise RuntimeError(key)
PY
sha256sum job.sbatch revision.txt peak_ledger_check.py checks.txt > artifacts.sha256
echo LEDGER_FIXTURE_VERIFIED > COMPLETE
