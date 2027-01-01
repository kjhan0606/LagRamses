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
[[ $label =~ ^z(0|[1-9][0-9]?)$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
for id in "$stage" "$planner_id" "$l" "$q"; do [[ $id =~ ^[1-9][0-9]*$ ]]; done
show(){ git -C "$repo" show "$rev:provenance/$1"; }
verify(){
    (cd "$1"; test ! -e FAILED; grep -Fxq "$2" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
}
submit_analysis(){
    local receipt=$1 log=$2 job
    shift 2
    sbatch --test-only "$@" >"$log" 2>&1 || return 1
    job=$(sbatch --parsable "$@" 2>>"$log") || return 1
    job=${job%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]] || return 1
    printf '%s\n' "$job" >"$receipt"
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
show tools/g451_l13_history.py >g451_l13_history.py
checkpoints=()
shared_number=
for model in l q; do
    job=${!model}
    run=$base/runs/g451_l13_${label}_${model}_$job
    grep -Fxq "$model $job" "$planner/children.txt"
    grep -Fxq "$rev" "$run/revision.txt"
    verify "$run" "G451_L13_${label^^}_VERIFIED $model"
    grep -Fxq "$(sha256sum "$planner/artifacts.sha256")" "$run/inputs.sha256"
    ancestry=$("$py" -sB g451_l13_history.py "$base/runs" "$label" "$model" "$job")
    read -r number <<<"$ancestry"
    [[ $number =~ ^[1-9][0-9]*$ && $number -ge 3 && ( -z $shared_number || $shared_number == "$number" ) ]]
    shared_number=$number
    "$py" -sB - "$run/policy.json" "$planner/plan.json" "$model" "$number" <<'PY'
import json
import sys

policy_file, plan_file, model, number = sys.argv[1:]
policy = json.loads(open(policy_file).read())
plan = json.loads(open(plan_file).read())['models'][model]
assert all(policy[key] == value for key, value in plan.items())
assert policy['output_number'] == int(number)
PY
    descendant=$run
    {
        read -r header
        read -r phase current
        [[ $phase == "$label" && $current == "$run" ]]
        while read -r phase parent; do
            verify "$parent" "G451_L13_${phase^^}_VERIFIED $model"
            grep -Fxq "$(sha256sum "$parent/checkpoint.sha256")" "$descendant/inputs.sha256"
            sha256sum "$parent/artifacts.sha256" >>parents.sha256
            descendant=$parent
        done
    } <<<"$ancestry"
    first=$descendant
    cmp "$first/capacity.json" "$staged/capacity.json"
    grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$first/inputs.sha256"
    sha256sum "$run"/{artifacts.sha256,summary.json,checkpoint.sha256} >>parents.sha256
    index=$(printf '%05d' "$number")
    checkpoint=output_$index/data_$index.h5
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
for name in g451_l13_pair test_g451_l13_pair g451_resolution g451_ic_resolution g451_l13_history g451_rar_epoch \
    g451_population g451_live_header peak_qpp_p3_epoch g451_repack g451_hilbert g451_rar \
    rar_zoom_matched_rar rar_zoom_force_convergence analyze_qumond_spherical_reference \
    rar_zoom_source rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups \
    g451_region_history g451_sf_coverage g451_birth_conditions g451_radial_flow zoom_inner_spin zoom_paired_ages \
    g451_rotation_extent g451_centre_rings g451_gas_report zoom_tag_spin lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    ngc2403_radial_contrast ngc2403_cpu512_radial_holdout lcdm_zoom_halo_particles \
    rar_zoom_birth_annuli rar_zoom_equal_gbar rar_zoom_field_split rar_zoom_spherical; do
    show "tools/$name.py" >"$name.py"
done
git -C "$repo" show "$rev:patch/cuRamses/hilbert.f90" >hilbert.f90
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
products=(tests.log particles.json report.json stellar_rar.json resolution.json gas_streaming.json rotation_review.json)
next=$("$py" -sB -c 'import sys; from g451_l13_history import LATE_SUCCESSORS; print(LATE_SUCCESSORS.get(sys.argv[1], ""))' "$label")
dependency=$SLURM_JOB_ID
if "$py" -sB -c 'import json; raise SystemExit(json.load(open("rotation_review.json"))["decision"] != "compare_stellar_frame_curves")'; then
    show tools/g451_l13_projected.sbatch >projected.sbatch
    options=(--kill-on-invalid-dep=yes --no-requeue --job-name="rar-g451-l13-$label-projected"
             --dependency="afterok:$SLURM_JOB_ID" --partition=normal,normal1,normal2 --ntasks=1
             --cpus-per-task=1 --mem=6G --time=02:00:00 "$out/projected.sbatch" "$rev" "$label" "$SLURM_JOB_ID")
    products+=(projected.sbatch projected-scheduler.log)
    if submit_analysis projected-job.txt projected-scheduler.log "${options[@]}"; then
        read -r projected_job <projected-job.txt
        dependency=$SLURM_JOB_ID:$projected_job
        products+=(projected-job.txt)
    else
        echo 'Could not register the projected rotation comparison.' | tee -a projected-scheduler.log >&2
        next=
    fi
fi
if [[ -n $next ]]; then
    show tools/g451_l13_restart.sbatch >restart.sbatch
    options=(--kill-on-invalid-dep=yes --no-requeue --job-name="rar-g451-l13-$next-plan"
             --dependency="afterok:$dependency"
             "$out/restart.sbatch" "$rev" "plan-$next" "$stage" "$l" "$q" "$SLURM_JOB_ID")
    products+=(restart.sbatch "$next-scheduler.log")
    if submit_analysis "$next-planner.txt" "$next-scheduler.log" "${options[@]}"; then
        products+=("$next-planner.txt")
    else
        printf 'Could not register the %s planner.\n' "$next" | tee -a "$next-scheduler.log" >&2
    fi
fi
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 snapshots.txt ledger_source.txt \
    "${products[@]}" >artifacts.sha256
echo "G451_L13_${label^^}_PAIR_VERIFIED" >COMPLETE
