#!/bin/bash
#SBATCH --job-name=rar-g434-origin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_origin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_zoom_origin_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
budget_job=$2
[[ "$budget_job" =~ ^[1-9][0-9]*$ ]]
tools=provenance/tools
cmp "$0" <(git -C "$repo" show "$rev:$tools/g434_zoom_origin_mass.sbatch")
source=$base/initial_conditions/qumond_g434_zoom_ic_1763070
reference=$base/runs/qumond_g434_sources_1764313
budget=$base/analysis/g434_zoom_tag_$budget_job
(cd "$budget"; grep -Fxq G434_ZOOM_TAG_BUDGET_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$reference"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 sha256sum --strict --status -c checkpoint.sha256)
(cd "$source"; grep -Fxq GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED COMPLETE
 awk '$2 ~ /^zoom\/ics\/level_0(08|09|10|11|12)\/ic_deltab$/ || $2=="zoom/ics/level_012/ic_refmap" {print}' artifacts.sha256 \
     | sha256sum --strict --status -c -)
out=$base/analysis/g434_zoom_origin_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" "$tools"/{g434_zoom_origin_mass,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,lcdm_g434_music_replay,ramses_snapshot_units}.py | tar -xf -
python=/home/kjhan/miniconda3/bin/python
for id in 1764143 1764313; do
    run=$base/runs/qumond_g434_sources_$id
    (cd "$run"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     awk '$2=="summary.json"{print}' artifacts.sha256 | sha256sum --strict --status -c -)
    "$python" -sB - "$run/summary.json" <<'PY'
import json,sys
from pathlib import Path
data=json.loads(Path(sys.argv[1]).read_text())
assert not data["regrids"] and data["leaves"]==data["final_leaves"]==72006460
assert not data["stars"] and not data["sinks"]
PY
    sha256sum "$run/summary.json" >> inputs.sha256
done
sha256sum job.sbatch revision.txt "$tools"/*.py "$budget/artifacts.sha256" "$source/artifacts.sha256" \
    "$reference/checkpoint.sha256" >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH "$python" -sB "$tools/g434_zoom_origin_mass.py" "$source/zoom/ics" \
    "$reference/output_00002/data_00002.h5" "$budget/tag_budget.json" > origin_mass.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 origin_mass.json > artifacts.sha256
printf 'G434_ZOOM_ORIGIN_MASS_VERIFIED\n' > COMPLETE
