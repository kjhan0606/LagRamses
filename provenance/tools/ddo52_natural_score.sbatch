#!/bin/bash
#SBATCH --job-name=rar-ddo52-natural-score
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_score_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_score_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
array=$2
[[ "$array" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_natural_score.sbatch")
campaign=$base/analysis/ddo52_natural_$array
out=$base/analysis/ddo52_natural_score_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/ddo52_natural_split.json" > plan.json
git -C "$repo" show "$rev:provenance/tools/ddo52_discrimination.py" > scorer.py
for index in {0..54}; do
    (
        cd "$campaign/task_$index"
        grep -Fxq DDO52_NATURAL_TRIAL_COMPLETE COMPLETE
        sha256sum --strict --status -c artifacts.sha256
        cmp plan.json "$out/plan.json"
        cat membership.tsv
    )
done > membership.tsv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
"${python[@]}" - "$base" <<'PY'
import json
from pathlib import Path
import sys

plan = json.loads(Path("plan.json").read_text())
base = Path(sys.argv[1])
manifest = {"calibration": [], "test": []}
for row, line in enumerate(Path("membership.tsv").read_text().splitlines()):
    index, group, seed, job = line.split()
    assert int(index) == row and job.isdecimal()
    manifest[group].append([int(seed), str(base / "analysis" / f"ddo52_field_pair_{job}")])
assert {group: [row[0] for row in rows] for group, rows in manifest.items()} == {
    group: plan[group] for group in manifest
}
if len({directory for rows in manifest.values() for _, directory in rows}) != 55:
    raise ValueError("Duplicate job directories in the frozen split")
with Path("manifest.json").open("x") as stream:
    json.dump(manifest, stream, indent=2)
    stream.write("\n")
PY
"${python[@]}" scorer.py manifest.json --plan plan.json > full_ring.json
"${python[@]}" scorer.py manifest.json --plan plan.json --sectors > sectors.json
sha256sum job.sbatch revision.txt plan.json scorer.py membership.tsv manifest.json \
    full_ring.json sectors.json > artifacts.sha256
printf '%s\n' DDO52_NATURAL_SPLIT_SCORED > COMPLETE
