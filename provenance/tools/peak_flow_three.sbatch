#!/bin/bash
#SBATCH --job-name=rar-flow-three
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_three_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_three_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_flow_three.sbatch")
out=$base/analysis/peak_flow_three_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_flow_resolution peak_fixed_sites peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
ln -s "$base/analysis/peak_quarter_recover_1781195" lcdm
ln -s "$base/analysis/peak_flow_resolution_1780660" pair
grep -Fxq LCDM100_LIMITED_QUARTER_VERIFIED lcdm/COMPLETE
grep -Fxq FLOW_measure_COMPLETE pair/COMPLETE
for d in lcdm pair;do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$d"/{COMPLETE,artifacts.sha256} >> sources.sha256
done
cmp peak_fixed_sites.py pair/peak_fixed_sites.py
cmp peak_limit_thermal.py pair/peak_limit_thermal.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - > measured.json <<'PY'
import json
from pathlib import Path
import numpy as np
from peak_fixed_sites import evaluate

previous=json.loads(Path("pair/measured.json").read_text())
xyz=np.asarray(previous["sites"])
assert previous["steps"]==[28,56] and xyz.shape==(54,3)
meta,values=evaluate("lcdm",xyz)
np.testing.assert_allclose(meta[0],previous["a"],rtol=1e-12,atol=0)
idx,=np.flatnonzero((xyz==[162,80,123]).all(axis=1))
steps=json.loads(Path("lcdm/summary.json").read_text())["steps"]
assert 109<=steps<=115
report=dict(a=meta[0],steps=[28,56,steps],sites=xyz.tolist(),fields={})
for key,field in previous["fields"].items():
    x,y,z=np.array(field["coarse"]),np.array(field["fine"]),values[key]
    d,e=abs(y-x),abs(z-y)
    report["fields"][key]=dict(quarter=z.tolist(),sensitive_site=[x[idx],y[idx],z[idx]],
        max_shift_site=xyz[e.argmax()].tolist(),smaller_shift_count=int((e<d).sum()),
        median_abs_shifts=[np.median(d),np.median(e)],max_abs_shifts=[d.max(),e.max()],
        sign_changes=np.flatnonzero(y*z<0).tolist())
    if key=="T_over_mu_K":
        report["thermal_over_10pct"]=np.flatnonzero(abs(z/y-1)>.1).tolist()
print(json.dumps(report,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 measured.json > artifacts.sha256
echo FLOW_THREE_MEASURED > COMPLETE
