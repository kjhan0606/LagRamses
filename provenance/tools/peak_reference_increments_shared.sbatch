#!/bin/bash
#SBATCH --job-name=rar-ref-increments
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_increments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_increments_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_increments_shared.sbatch")
[[ ${2:-} =~ ^[0-9]+$ ]]
out=$base/peak_reference_increments_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/results/peak_common_increment_1777577/summary.json" > original.json
for mode in pilot_fields reference;do
    id=1782171
    if [[ $mode == reference ]];then id=$2;fi
    src=$base/peak_common_increment_$id
    (cd "$src";grep -Fxq COMMON_INCREMENT_VERIFIED COMPLETE;grep -Fxq "$mode" mode.txt
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    expected=b72b45a7
    if [[ $mode == reference ]];then expected=$rev;fi
    cmp "$src/revision.txt" <(git -C "$repo" rev-parse "$expected")
    cp "$src/summary.json" "$mode.json"
    sha256sum "$src"/{summary.json,artifacts.sha256} >> sources.sha256
done
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import json, math
from pathlib import Path
def read(name):
    return json.loads(Path(name + ".json").read_text())
old, pilot, ref = map(read, ("original", "pilot_fields", "reference"))
def check(a, b):
    assert math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-15), (a,b)
for branch in ("q","l"):
    assert old[branch] == pilot[branch]
    for key in ("dx_kpc", "aexp"):
        check(pilot[branch][key],ref[branch][key])
assert old["common_cells"] == pilot["common_cells"]
rows = []
for sep in ("1","4","16"):
    for cut in ("1","3","6"):
        baseline = old["increments_ms2"][sep][cut]
        repeat = pilot["increments_ms2"][sep][cut]
        assert baseline["pairs"] == repeat["pairs"]
        for key in ("q_rms", "ratio", "cosine"):
            check(baseline[key],repeat[key])
        check(baseline["lcdm_rms"],repeat["reference_rms"])
        for field in ("increments_ms2","increments_kms"):
            p,r = (data[field][sep][cut] for data in (pilot,ref))
            for x in (p,r):
                assert x["reference"] == "lcdm" and x["pairs"] > 0
                check(x["q_rms"]/x["reference_rms"],x["ratio"])
            rows.append(dict(field=field, separation_kpc=int(sep)*ref["q"]["dx_kpc"],
                             depth_cells=int(cut),pilot=p,calibrated=r,
                             q_factor=r["q_rms"]/p["q_rms"],lcdm_factor=r["reference_rms"]/p["reference_rms"],
                             ratio_factor=r["ratio"]/p["ratio"],cosine_change=r["cosine"]-p["cosine"]))
Path("summary.json").write_text(json.dumps(dict(a=ref["q"]["aexp"],rows=rows,
    scope="Each pair uses its own shared coverage. Counts may differ across calibrations. No causal attribution."),
    indent=2,allow_nan=False)+"\n")
PY
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt sources.sha256 *.json > artifacts.sha256
echo REFERENCE_INCREMENTS_VERIFIED > COMPLETE
