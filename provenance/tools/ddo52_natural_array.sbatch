#!/bin/bash
#SBATCH --job-name=rar-ddo52-natural
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:35:00
#SBATCH --array=0-54%4
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_natural_%A_%a.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_natural_array.sbatch")
# Reserve capacity for this trial and record the frozen split for the audit.
df -B1 --output=avail "$base" | awk 'NR==2 {exit !($1 > 1610612736)}'
campaign=$base/analysis/ddo52_natural_$SLURM_ARRAY_JOB_ID
index=$SLURM_ARRAY_TASK_ID
mkdir -p "$campaign"
task=$campaign/task_$index
mkdir "$task"
cd "$task"
trap 'touch FAILED' ERR
git -C "$repo" show "$rev:provenance/ddo52_natural_split.json" > plan.json
printf '7eaa14e3991794f01679c3b634c653378674a5947a06f7593780d24e950840a9  plan.json\n' |
    sha256sum --strict --status -c -
read -r code seed group weighting response radial cutoff < <(
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - "$index" <<'PY'
import json
import sys
from pathlib import Path

plan = json.loads(Path("plan.json").read_text())
assert plan["smooth_null"]
choices = [(group, seed) for group in ("calibration", "test") for seed in plan[group]]
assert len(choices) == len({seed for _, seed in choices}) == 55
group, seed = choices[int(sys.argv[1])]
setup = plan["settings"]
print(plan["revision"], seed, group, setup["weighting"], setup["response"],
      setup["radial_kms"], setup["cutoff_arcsec"])
PY
)
git -C "$repo" show "$code:provenance/tools/ddo52_field_pair.sbatch" > runner.sbatch
printf '%s\t%s\t%s\t%s\n' "$index" "$group" "$seed" "$SLURM_JOB_ID" > membership.tsv
bash runner.sbatch "$code" "$seed" "$weighting" "$response" "$radial" "$cutoff" --smooth-null
test "$(du -sb "$base/analysis/ddo52_field_pair_$SLURM_JOB_ID" | cut -f1)" -le 1610612736
sha256sum plan.json runner.sbatch membership.tsv > artifacts.sha256
printf '%s\n' DDO52_NATURAL_TRIAL_COMPLETE > COMPLETE
