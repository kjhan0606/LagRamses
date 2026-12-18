#!/bin/bash
#SBATCH --job-name=rar-ref14-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_pair.sbatch")
out=$base/analysis/peak_reference_pair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/runs/peak_ledger_run_${2:?}" l
ln -s "$base/runs/peak_ledger_qrun_${3:?}" q
ln -s "$base/analysis/peak_ledger_summary_${4:?}" thermal
test "$(realpath thermal/run)" = "$(realpath l)"
grep -Fxq LEDGER_SUMMARY_VERIFIED thermal/COMPLETE
(cd thermal;sha256sum --strict --status -c artifacts.sha256 sources.sha256)
for b in q l;do
    grep -Fxq "REFERENCE_LEDGER_VERIFIED $b" "$b/COMPLETE"
    (cd "$b";sha256sum --strict --status -c artifacts.sha256 ledger.sha256 inputs.sha256 calibrated.sha256)
    test -z "$(find -H "$b" -maxdepth 1 \( -name 'output_*[0-9]' -o -name 'backup_*' \) -print -quit)"
done
git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/products.sha256" > products.sha256
sha256sum {l,q,thermal}/artifacts.sha256 {l,q}/calibrated.sha256 products.sha256 > sources.sha256
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json, math, hashlib
from pathlib import Path

def get(p):
    return json.loads(Path(p).read_text())

def manifest(p):
    return {name:key for key,name in (line.split() for line in Path(p).read_text().splitlines())}

ic=manifest("products.sha256")
report={}
for b in ("l","q"):
    hashes=manifest(b+"/calibrated.sha256")
    assert hashes["/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_reference_zoom_1781057/products.sha256"]==hashlib.sha256(Path("products.sha256").read_bytes()).hexdigest()
    n=0
    for name,key in ic.items():
        if name.startswith(b+"/ics/") and "pvar" not in name:
            _,_,lev,f=name.split("/")
            assert hashes[f"ic{int(lev[-3:])}/{f}"]==key
            n+=1
    assert n==(77 if b=="l" else 35)
    info=get(b+"/summary.json")
    stats=get("thermal/summary.json" if b=="l" else "q/ledger.json")
    a=info["final_a" if b=="l" else "final_scale_factor"]
    assert .01<a<.01001
    leaves=stats["leaves"] if b=="l" else info["leaves"]
    assert stats["remote"]>0 and stats["max_scaled_error"]<=64*math.ulp(1.)
    report[b]=dict(a=a,leaves=leaves,verified_fields=n,gas_mass=info["gas_mass"],
                   **{k:stats[k] for k in ("remote","subfaces","max_scaled_error","changed_evaluations")})
assert math.isclose(report["l"]["a"],report["q"]["a"],rel_tol=1e-12,abs_tol=0.)
report["scope"]="One initial step. Mesh populations differ. Flux accounting does not validate force accuracy or evolved feedback."
print(json.dumps(report,allow_nan=False,indent=2))
PY
sha256sum --strict --status -c sources.sha256
sha256sum summary.json sources.sha256 products.sha256 job.sbatch revision.txt > artifacts.sha256
echo REFERENCE_PAIR_STEP_VERIFIED > COMPLETE
