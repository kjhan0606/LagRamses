#!/bin/bash
#SBATCH --job-name=rar-ddo52-calibrate
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_calibration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_calibration_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
array=$2
[[ "$array" =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_natural_calibration.sbatch")
out=$base/analysis/ddo52_natural_calibration_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/ddo52_natural_split.json" > plan.json
git -C "$repo" show "$rev:provenance/tools/ddo52_discrimination.py" > scorer.py
for index in {0..18}; do
    (
        cd "$base/analysis/ddo52_natural_$array/task_$index"
        grep -Fxq DDO52_NATURAL_TRIAL_COMPLETE COMPLETE
        sha256sum --strict --status -c artifacts.sha256
        cmp plan.json "$out/plan.json"
        cat membership.tsv
    )
done > membership.tsv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${python[@]}" - "$base" <<'PYTHON'
import json
from pathlib import Path
import sys

plan = json.loads(Path("plan.json").read_text())
manifest = {"calibration": [], "test": []}
for expected, line in enumerate(Path("membership.tsv").read_text().splitlines()):
    index, label, seed, job = line.split()
    if int(index) != expected or label != "calibration" or not job.isdecimal():
        raise ValueError("Unexpected non-calibration task record")
    manifest[label].append([int(seed), str(Path(sys.argv[1],"analysis",f"ddo52_field_pair_{job}"))])
if [row[0] for row in manifest["calibration"]] != plan["calibration"]:
    raise ValueError("Seed membership changed")
if len({row[1] for row in manifest["calibration"]}) != len(plan["calibration"]):
    raise ValueError("Duplicate recovery job")
Path("manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
PYTHON
"${python[@]}" scorer.py manifest.json --plan plan.json --calibration-only > calibration.json
sha256sum job.sbatch revision.txt plan.json scorer.py membership.tsv manifest.json calibration.json > artifacts.sha256
printf '%s\n' DDO52_NATURAL_CALIBRATION_VERIFIED > COMPLETE
