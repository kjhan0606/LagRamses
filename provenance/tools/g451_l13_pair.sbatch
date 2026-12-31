#!/bin/bash
#SBATCH --job-name=rar-g451-l13-z49-pair
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_pair_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 stage=$2 planner_id=$3 l=$4 q=$5 label=${6:-z49}
[[ ( $# == 5 || $# == 6 ) && $rev =~ ^[a-f0-9]{40}$ && $l != "$q" ]]
case $label in
    z49) number=00003 ;;
    z39) number=00004 ;;
    *) exit 2 ;;
esac
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
for id in "$stage" "$planner_id" "$l" "$q"; do [[ $id =~ ^[1-9][0-9]*$ ]]; done
show(){ git -C "$repo" show "$rev:provenance/$1"; }
verify(){
    (cd "$1"; test ! -e FAILED; grep -Fxq "$2" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
}
py=/home/kjhan/miniconda3/bin/python
cmp "$0" <(show tools/g451_l13_pair.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
planner=$base/analysis/g451_l13_${label}_plan_$planner_id
staged=$base/initial_conditions/g451_reader_inputs_$stage
out=$base/analysis/g451_l13_${label}_pair_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
verify "$planner" "G451_L13_${label^^}_RUNS_SUBMITTED"
grep -Fxq "$rev" "$planner/revision.txt"
grep -Fxq "$SLURM_JOB_ID" "$planner/$label-analysis.txt"
verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
sha256sum "$planner/artifacts.sha256" "$staged"/{artifacts.sha256,capacity.json} >parents.sha256
cp "$staged/capacity.json" .
checkpoints=()
for model in l q; do
    job=${!model}
    run=$base/runs/g451_l13_${label}_${model}_$job
    grep -Fxq "$model $job" "$planner/children.txt"
    grep -Fxq "$rev" "$run/revision.txt"
    verify "$run" "G451_L13_${label^^}_VERIFIED $model"
    grep -Fxq "$(sha256sum "$planner/artifacts.sha256")" "$run/inputs.sha256"
    ancestors=$("$py" -sB - "$run/policy.json" "$planner/plan.json" "$model" "$base" "$label" <<'PY'
import json
from pathlib import Path
import re
import sys

policy_file, plan_file, model, base, label = sys.argv[1:]
policy = json.loads(Path(policy_file).read_text())
plan = json.loads(Path(plan_file).read_text())['models'][model]
assert all(policy[key] == value for key, value in plan.items())
assert policy['output_number'] == {"z49": 3, "z39": 4}[label]
parents = {"z49": ("z71", "epoch"), "z39": ("z49", "z71", "epoch")}[label]
for stage in parents:
    job = str(policy['parent_job'])
    assert re.fullmatch(r'[1-9][0-9]*', job)
    path = Path(base) / 'runs' / f'g451_l13_{stage}_{model}_{job}'
    assert path == Path(policy['parent'])
    print(stage, path)
    if stage != "epoch":
        policy = json.loads((path / 'policy.json').read_text())
PY
    )
    descendant=$run
    while read -r phase parent; do
        verify "$parent" "G451_L13_${phase^^}_VERIFIED $model"
        grep -Fxq "$(sha256sum "$parent/checkpoint.sha256")" "$descendant/inputs.sha256"
        sha256sum "$parent/artifacts.sha256" >>parents.sha256
        descendant=$parent
    done <<<"$ancestors"
    first=$descendant
    cmp "$first/capacity.json" "$staged/capacity.json"
    grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$first/inputs.sha256"
    sha256sum "$run"/{artifacts.sha256,summary.json,checkpoint.sha256} >>parents.sha256
    checkpoint=output_$number/data_$number.h5
    (cd "$run"; test ! -L "$checkpoint"; grep -Fq "  $checkpoint" checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
    checkpoints+=("$run/$checkpoint")
    if [[ $model == l ]]; then
        first_file=output_00001/data_00001.h5
        (cd "$first"; test ! -L "$first_file"; grep -Fq "  $first_file" checkpoint.sha256
         sha256sum --strict --status -c checkpoint.sha256)
        origin=$first/$first_file
        sha256sum "$first/checkpoint.sha256" >>parents.sha256
    fi
done
for name in g451_l13_pair test_g451_l13_pair g451_resolution g451_ic_resolution g451_rar_epoch \
    g451_population g451_live_header peak_qpp_p3_epoch g451_repack g451_hilbert g451_rar \
    rar_zoom_matched_rar rar_zoom_force_convergence analyze_qumond_spherical_reference \
    rar_zoom_source rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups \
    g451_region_history g451_radial_flow zoom_inner_spin zoom_paired_ages \
    g451_rotation_extent g451_centre_rings g451_gas_report zoom_tag_spin lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    ngc2403_radial_contrast ngc2403_cpu512_radial_holdout lcdm_zoom_halo_particles \
    rar_zoom_birth_annuli rar_zoom_equal_gbar rar_zoom_field_split rar_zoom_spherical; do
    show "tools/$name.py" >"$name.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
catalogue=results/g451_region_history_1860287
show "$catalogue/parent_cells.csv.gz" >parent_cells.csv.gz
show "$catalogue/artifacts.sha256" | awk '$2=="parent_cells.csv.gz"' | sha256sum --strict --status -c -
printf 'l13-%s %s %s\n' "$label" "${checkpoints[@]}" >snapshots.txt
echo "$origin" >ledger_source.txt
sha256sum job.sbatch revision.txt *.py hilbert.f90 capacity.json parent_cells.csv.gz parents.sha256 \
    snapshots.txt ledger_source.txt >inputs.sha256
"$py" -sB test_g451_l13_pair.py >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
"$py" -sB g451_l13_pair.py "${checkpoints[@]}" "$origin" capacity.json "l13-$label"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 snapshots.txt ledger_source.txt \
    tests.log particles.json report.json stellar_rar.json resolution.json gas_streaming.json >artifacts.sha256
echo "G451_L13_${label^^}_PAIR_VERIFIED" >COMPLETE
