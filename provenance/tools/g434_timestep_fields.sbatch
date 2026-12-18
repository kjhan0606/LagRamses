#!/bin/bash
#SBATCH --job-name=rar-g434-dt-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_timestep_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_timestep_fields_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
job=$2
comparison=${3:-timestep}
options=()
reference_job=1764616
reference_file=output_00003/data_00003.h5
later=false
if [[ "$comparison" == directional-jeans ]]; then
    comparison=newtonian
    options=(--directional-jeans)
elif [[ "$comparison" == newtonian-step72 ]]; then
    comparison=newtonian
    reference_job=1765622
    reference_file=output_00004/data_00004.h5
    candidate_output=00002
    parents=(1764616 1765503)
    options=(--reference-step 72)
    later=true
elif [[ "$comparison" == newtonian-step195 ]]; then
    comparison=newtonian
    reference_job=1765639
    reference_file=output_00005/data_00005.h5
    candidate_output=00003
    parents=(1765622 1766352)
    options=(--reference-step 195)
    later=true
fi
[[ "$job" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_timestep_fields.sbatch")
early=$base/runs/qumond_g434_sources_$reference_job
late=$base/runs/qumond_g434_sources_$job
mask=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008/ic_refmap
(cd "$early"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
case "$comparison" in
    timestep)
        marker=G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED
        candidate=output_00003/data_00003.h5
        ;;
    newtonian)
        marker=G434_NEWTON_GRAVITY_CONTROL_VERIFIED
        candidate=output_00001/data_00001.h5
        if [[ "$later" == true ]]; then candidate=output_$candidate_output/data_$candidate_output.h5; fi
        ;;
    *) exit 2 ;;
esac
(cd "$late"; grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
if [[ "$later" == true ]]; then
    runs=("$early" "$late")
    for i in 0 1; do
        manifest=$base/runs/qumond_g434_sources_${parents[i]}/checkpoint.sha256
        grep -F "  $manifest" "${runs[i]}/parents.sha256" | sha256sum --strict --status -c -
    done
else
    grep -Fq " $early/artifacts.sha256" "$late/parents.sha256"
fi
out=$base/analysis/g434_timestep_fields_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/{g434_timestep_fields,g434_jeans_response,g434_jeans_snapshot,g434_matched_thermal,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar xf -
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" > inputs.sha256
sha256sum job.sbatch revision.txt provenance/tools/*.py "$early/checkpoint.sha256" \
    "$late/checkpoint.sha256" >> inputs.sha256
if [[ "$later" == false ]]; then sha256sum "$late/comparison.json" >> inputs.sha256; fi
sha256sum --strict --status -c inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$python" -sB provenance/tools/g434_timestep_fields.py \
    "$early/$reference_file" "$late/$candidate" "$mask" fields.json --comparison "$comparison" "${options[@]}"
products=(fields.json)
if [[ "$comparison" == newtonian && "$later" == false ]]; then
    timestep=$base/analysis/g434_timestep_fields_1765341
    (cd "$timestep"
     grep -Fxq G434_QUMOND_TIMESTEP_FIELDS_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    grep -Fq "$early/checkpoint.sha256" "$timestep/inputs.sha256"
    sha256sum "$timestep/artifacts.sha256" >> inputs.sha256
    "$python" -sB - "$timestep/fields.json" <<'PYTHON' > criteria.json
import json
import math
from pathlib import Path
import sys

field = json.loads(Path("fields.json").read_text())
timestep = json.loads(Path(sys.argv[1]).read_text())
if (
    not math.isclose(timestep["scale_factor"], field["scale_factor"], rel_tol=1e-11)
    or timestep["reference_step"] != field["reference_step"]
    or set(timestep["regions"]) != set(field["regions"])
):
    raise ValueError("Expected the same QUMOND reference epoch and regions")
criteria = {}
for region, signal in field["regions"].items():
    error = timestep["regions"][region]
    if signal["leaves"] != error["leaves"] or set(signal["fields"]) != set(error["fields"]):
        raise ValueError("Timestep error and gravity signals differ in sampling")
    criteria[region] = {}
    for name, value in signal["fields"].items():
        amplitude = value["relative_rms_error"]
        ratio = error["fields"][name]["relative_rms_error"] / amplitude if amplitude else None
        criteria[region][name] = {"timestep_to_signal_ratio": ratio, "below_0_1": ratio is not None and ratio < 0.1}
print(json.dumps(criteria, indent=2, allow_nan=False))
PYTHON
    products+=(criteria.json)
fi
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 "${products[@]}" > artifacts.sha256
if [[ "$comparison" == newtonian ]]; then
    printf '%s\n' G434_MATCHED_GRAVITY_FIELDS_VERIFIED > COMPLETE
else
    printf '%s\n' G434_QUMOND_TIMESTEP_FIELDS_VERIFIED > COMPLETE
fi
