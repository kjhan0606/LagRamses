#!/bin/bash
#SBATCH --job-name=rar-g451-l13-z71
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l13_restart.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE -u PYTHONHOME /home/kjhan/miniconda3/bin/python -sB "$@"; }
verify(){
    (cd "$1"; test ! -e FAILED
     grep -Fxq "$2" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
}
init(){
    mkdir "$out"; cd "$out"
    trap 'echo "$LINENO" >FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
}
modules(){
    local f
    for f in g451_l13_restart g451_l13_continue g451_rank_epoch g451_population g451_live_header \
             g451_writer g451_resources zoom_epoch peak_qpp_p3_epoch ramses_snapshot_units \
             g451_budget zoom_checkpoint_outlook g451_l13_history; do
        show "$f.py" >"$f.py"
    done
}
submit(){
    local name=$1 depends=$2
    shift 2
    local job
    local options=(--no-requeue --kill-on-invalid-dep=yes --job-name="$name"
                   --dependency="afterok:$depends" "$@")
    sbatch --test-only "${options[@]}" >&2 || return 1
    job=$(sbatch --parsable "${options[@]}") || return 1
    job=${job%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]] || return 1
    printf '%s\n' "$job"
}
verify_reference(){
    local phase=$1 spec model id run marker
    local refs
    case $phase in
        z49)
            refs=(l:1804836 q:1804835)
            marker=G451_STEP621_VERIFIED
            ;;
        z59)
            refs=(l:1804770 q:1804769)
            marker=G451_EXTENDED_VERIFIED
            ;;
        *) return 2 ;;
    esac
    for spec in "${refs[@]}"; do
        IFS=: read -r model id <<<"$spec"
        if [[ $phase == z49 ]]; then run=$base/runs/g451_step621_${model}_$id
        else run=$base/runs/g451_extend_${model}_$id; fi
        verify "$run" "$marker $model"
        sha256sum "$run"/{artifacts.sha256,summary.json} >>parents.sha256
    done
}
case $mode in
    register)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
        first=$base/analysis/g451_l13_continue_$3
        stage=$4
        out=$base/analysis/g451_l13_z71_registration_$SLURM_JOB_ID
        init
        if grep -Fxq G451_L13_EPOCHS_RESOURCE_REVIEW "$first/COMPLETE"; then
            verify "$first" G451_L13_EPOCHS_RESOURCE_REVIEW
            cp "$first/plan.json" .
            sha256sum "$first/artifacts.sha256" job.sbatch revision.txt plan.json >artifacts.sha256
            echo G451_L13_Z71_AWAITS_FIRST_EPOCH >COMPLETE
            exit 0
        fi
        verify "$first" G451_L13_EPOCHS_SUBMITTED
        py - "$first/children.jsonl" "$stage" >jobs.txt <<'PY'
import json
from pathlib import Path
import re
import sys

rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
jobs = {r["model"]: r["job"] for r in rows}
assert len(rows) == 2 and set(jobs) == {"l", "q"} and jobs["l"] != jobs["q"]
for row in rows:
    assert re.fullmatch(r"[1-9][0-9]*", row["job"])
    assert row["command"][-6:-2] == [row["model"], "g451", sys.argv[2], "l13_epoch"]
print(jobs["l"], jobs["q"])
PY
        read -r l q <jobs.txt
        # Both the launch controller and the actual snapshots must succeed.
        submit rar-g451-l13-z71-plan "$SLURM_JOB_ID:$l:$q" \
            "$out/job.sbatch" "$rev" plan "$stage" "$l" "$q" >planner.txt
        sha256sum "$first/artifacts.sha256" job.sbatch revision.txt jobs.txt planner.txt >artifacts.sha256
        echo G451_L13_Z71_PLANNER_SUBMITTED >COMPLETE
        ;;
    plan-l12-z71)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
        stage=$3
        comparison=$base/analysis/g451_ic_resolution_compare_$4
        staged=$base/initial_conditions/g451_reader_inputs_$stage
        out=$base/analysis/g451_l12_z71_plan_$SLURM_JOB_ID
        init
        verify "$comparison" "G451_IC_RESOLUTION_VERIFIED compare"
        verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
        grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$comparison/initial_inputs.sha256"
        mapfile -t runs <"$comparison/runs.txt"
        [[ ${#runs[@]} == 4 ]]
        l=${runs[0]##*_}
        q=${runs[2]##*_}
        [[ $l =~ ^[1-9][0-9]*$ && $q =~ ^[1-9][0-9]*$ && $l != "$q" ]]
        [[ ${runs[0]} == "$base/runs/g451_l12_epoch_l_$l" && ${runs[2]} == "$base/runs/g451_l12_epoch_q_$q" ]]
        cp "$comparison/runs.txt" comparison_runs.txt
        sha256sum "$staged/artifacts.sha256" "$comparison/"{artifacts.sha256,comparison.json} >parents.sha256
        declare -A first_jobs=([l]=1801900 [q]=1801899)
        declare -A next_jobs=([l]=1802556 [q]=1802555)
        for model in l q; do
            job=${!model}
            parent=$base/runs/g451_l12_epoch_${model}_$job
            first_reference=$base/runs/g451_epoch_${model}_${first_jobs[$model]}
            next_reference=$base/runs/g451_resume_${model}_${next_jobs[$model]}
            verify "$parent" "G451_L12_EPOCH_VERIFIED $model"
            verify "$first_reference" "G451_EPOCH_VERIFIED $model"
            verify "$next_reference" "G451_RESUMED_VERIFIED $model"
            sha256sum "$parent/"{artifacts.sha256,checkpoint.sha256,reader.json,policy.json} \
                "$first_reference/artifacts.sha256" "$next_reference/artifacts.sha256" >>parents.sha256
        done
        modules
        sacct -P --units=K -j "$l,$q,1801900,1801899,1802556,1802555" \
            -o JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
        py g451_l13_restart.py "$mode" "$base" "$stage" "$l" "$q" >plan.json
        cat plan.json
        products=(plan.json l.nml q.nml)
        marker=G451_L12_Z71_RESOURCE_REVIEW
        if py -c 'import json; raise SystemExit(not json.load(open("plan.json"))["ready"])'; then
            for model in l q; do
                read -r ranks mem hours < <(py -c '
import json, sys
p = json.load(open("plan.json"))["models"][sys.argv[1]]
print(p["ranks"], p["rank_gib"], p["requested_hours"])' "$model")
                job=$(submit "rar-g451-l12-z71-$model" "$SLURM_JOB_ID" --partition=normal,normal1,normal2 \
                    --ntasks="$ranks" --mem-per-cpu="${mem}G" --time="${hours}:00:00" --nice=100 \
                    "$out/job.sbatch" "$rev" run-l12-z71 "$SLURM_JOB_ID" "$model")
                printf '%s %s\n' "$model" "$job" >>children.txt
            done
            products+=(children.txt)
            marker=G451_L12_Z71_RUNS_SUBMITTED
        fi
        sha256sum --strict --status -c parents.sha256
        sha256sum job.sbatch revision.txt *.py accounting.psv comparison_runs.txt parents.sha256 \
            "${products[@]}" >artifacts.sha256
        printf '%s\n' "$marker" >COMPLETE
        ;;
    register-l12-z49)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ ]]
        low=$base/analysis/g451_l12_z71_plan_$3
        staged=$base/initial_conditions/g451_reader_inputs_$4
        out=$base/analysis/g451_l12_z49_registration_$SLURM_JOB_ID
        init
        verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
        sha256sum "$low/artifacts.sha256" "$staged/artifacts.sha256" >parents.sha256
        grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$low/parents.sha256"
        if grep -Fxq G451_L12_Z71_RESOURCE_REVIEW "$low/COMPLETE"; then
            verify "$low" G451_L12_Z71_RESOURCE_REVIEW
            cp "$low/plan.json" .
            sha256sum job.sbatch revision.txt parents.sha256 plan.json >artifacts.sha256
            echo G451_L12_Z49_AWAITS_Z71_OUTPUTS >COMPLETE
            exit 0
        fi
        verify "$low" G451_L12_Z71_RUNS_SUBMITTED
        mapfile -t pair <"$low/children.txt"
        [[ ${#pair[@]} == 2 && ${pair[0]} =~ ^l[[:blank:]][1-9][0-9]*$ && ${pair[1]} =~ ^q[[:blank:]][1-9][0-9]*$ ]]
        l=${pair[0]:2} q=${pair[1]:2}
        [[ $l != "$q" ]]
        sacct -X -n -P -j "$l,$q" -o JobIDRaw,State,ExitCode >prerequisites.psv
        dependencies=$(py - "$SLURM_JOB_ID" "$l" "$q" <<'PY'
from pathlib import Path
import sys

states = {row[0]: tuple(row[1:]) for line in Path("prerequisites.psv").read_text().splitlines()
          if line and len(row := line.split("|")) == 3}
registrar, *children = sys.argv[1:]
waiting = [registrar]
for job in children:
    if states.get(job) == ("COMPLETED", "0:0"):
        continue
    if job in states and states[job][0] not in ("PENDING", "RUNNING", "CONFIGURING", "COMPLETING"):
        raise ValueError(f"L12 redshift-71 job {job} did not complete successfully")
    waiting.append(job)
print(":".join(waiting))
PY
)
        cp "$low/children.txt" z71-jobs.txt
        submit rar-g451-l12-z49-plan "$dependencies" --nice=100 --chdir="$out" \
            "$out/job.sbatch" "$rev" plan-l12-z49 "$4" "$l" "$q" "$3" >planner.txt
        sha256sum job.sbatch revision.txt parents.sha256 prerequisites.psv z71-jobs.txt planner.txt >artifacts.sha256
        echo G451_L12_Z49_PLANNER_SUBMITTED >COMPLETE
        ;;
    plan-l12-z[0-9]*)
        [[ ( $# == 6 || $# == 7 ) && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[1-9][0-9]*$ &&
           $4 != "$5" && $6 =~ ^[1-9][0-9]*$ ]]
        stage=$3 left=$4 right=$5 origin=$6
        goal=${mode#plan-l12-}
        goal=${goal%-continue}
        [[ $goal =~ ^z(49|39|29|24|19|14|9|7|4|3|2|1|0)$ ]]
        staged=$base/initial_conditions/g451_reader_inputs_$stage
        out=$base/analysis/g451_l12_${goal}_plan_$SLURM_JOB_ID
        init
        verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
        modules
        origin_epoch=$(py -c 'import sys; from g451_l13_history import l12_origin_epoch; print(l12_origin_epoch(sys.argv[1], sys.argv[2] or None))' "$goal" "${7-}")
        low=$base/analysis/g451_l12_${origin_epoch}_plan_$origin
        previous=$origin_epoch
        if [[ $mode == *-continue ]]; then previous=$goal-part; fi
        verify "$low" "G451_L12_${origin_epoch^^}_RUNS_SUBMITTED"
        grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$low/parents.sha256"
        sha256sum "$staged/artifacts.sha256" "$low/artifacts.sha256" >parents.sha256
        verify_reference z59
        verify_reference z49
        accounts=$left,$right,1804770,1804769,1804836,1804835
        if [[ $goal != z49 ]]; then
            llf=$base/runs/g451_z39_q_1910324
            verify "$llf" 'G451_Z39_VERIFIED q'
            sha256sum "$llf"/{artifacts.sha256,summary.json,policy.json} >>parents.sha256
            accounts+=,1910324
        fi
        for spec in "l:$left:1802556" "q:$right:1802555"; do
            IFS=: read -r model id reference <<<"$spec"
            old=$base/runs/g451_resume_${model}_$reference
            verify "$old" "G451_RESUMED_VERIFIED $model"
            sha256sum "$old/artifacts.sha256" >>parents.sha256
            ancestry=$(py g451_l13_history.py "$base/runs" "$previous" "$model" "$id" 12)
            descendant=
            saw_origin=no
            {
                read -r number
                [[ $number =~ ^[1-9][0-9]*$ && $number -ge 2 ]]
                while read -r phase run; do
                    verify "$run" "G451_L12_${phase^^}_VERIFIED $model"
                    if [[ -n $descendant ]]; then
                        grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$descendant/inputs.sha256"
                    fi
                    if [[ $phase == "$origin_epoch" ]]; then
                        grep -Fxq "$model ${run##*_}" "$low/children.txt"
                        grep -Fxq "$(sha256sum "$low/artifacts.sha256")" "$run/inputs.sha256"
                        saw_origin=yes
                    fi
                    sha256sum "$run/"{artifacts.sha256,checkpoint.sha256} >>parents.sha256
                    descendant=$run
                done
            } <<<"$ancestry"
            [[ $saw_origin == yes ]]
        done
        sacct -P --units=K -j "$accounts" \
            -o JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
        py g451_l13_restart.py "$mode" "$base" "$stage" "$left" "$right" "$origin_epoch" >plan.json
        cat plan.json
        products=(plan.json l.nml q.nml)
        marker=G451_L12_${goal^^}_RESOURCE_REVIEW
        if py -c 'import json; raise SystemExit(not json.load(open("plan.json"))["ready"])'; then
            label=$(py -c 'import json; print(json.load(open("plan.json"))["output_label"])')
            [[ $label == "$goal" || $label == "$goal-part" ]]
            for model in l q; do
                read -r ranks mem hours < <(py -c '
import json, sys
plan = json.load(open("plan.json"))["models"][sys.argv[1]]
print(plan["ranks"], plan["rank_gib"], plan["requested_hours"])' "$model")
                job=$(submit "rar-g451-l12-$label-$model" "$SLURM_JOB_ID" --partition=normal,normal1,normal2 \
                    --ntasks="$ranks" --mem-per-cpu="${mem}G" --time="${hours}:00:00" --nice=100 --chdir="$out" \
                    "$out/job.sbatch" "$rev" "run-l12-$label" "$SLURM_JOB_ID" "$model")
                printf '%s %s\n' "$model" "$job" >>children.txt
            done
            products+=(children.txt)
            marker=G451_L12_${label^^}_RUNS_SUBMITTED
            if [[ $label == "$goal-part" ]]; then
                read -r _ l < <(sed -n '1p' children.txt)
                read -r _ q < <(sed -n '2p' children.txt)
                submit "rar-g451-l12-$goal-plan" "$SLURM_JOB_ID:$l:$q" --nice=100 --chdir="$out" \
                    "$out/job.sbatch" "$rev" "plan-l12-$goal-continue" "$stage" "$l" "$q" "$origin" "$origin_epoch" >"$goal-planner.txt"
                products+=("$goal-planner.txt")
            fi
        fi
        sha256sum --strict --status -c parents.sha256
        sha256sum job.sbatch revision.txt *.py accounting.psv parents.sha256 "${products[@]}" >artifacts.sha256
        echo "$marker" >COMPLETE
        ;;
    plan|plan-z[0-9]*)
        [[ ( $# == 5 || $# == 6 || $# == 7 ) && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[1-9][0-9]*$ && $4 != "$5" ]]
        stage=$3 left=$4 right=$5 label=${mode#plan-}
        case $mode in
            plan) label=z71 ;;
            plan-z*-tail|plan-z*-continue) label=${label%-*} ;;
        esac
        [[ $label =~ ^z(0|[1-9][0-9]?)(-mid)?$ ]]
        staged=$base/initial_conditions/g451_reader_inputs_$stage
        out=$base/analysis/g451_l13_${label}_plan_$SLURM_JOB_ID
        init
        verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
        sha256sum "$staged/artifacts.sha256" >parents.sha256
        modules
        review=
        snapshots=()
        resume_products=()
        stopped_planner=
        claim_resume(){
            if [[ -n $stopped_planner ]]; then
                if [[ $label == *-mid ]]; then
                    grep -Fxq "$SLURM_JOB_ID" "$resume_claim/midpoint.txt"
                else
                    mkdir "$resume_claim"
                    printf '%s\n' "$SLURM_JOB_ID" >"$resume_claim/planner.txt"
                fi
            fi
        }
        if [[ $mode == plan ]]; then
            [[ $# == 5 ]]
            for spec in "l:$left:1801900:1802556" "q:$right:1801899:1802555"; do
                IFS=: read -r model id old_first old_next <<<"$spec"
                parent=$base/runs/g451_l13_epoch_${model}_$id
                first=$base/runs/g451_epoch_${model}_$old_first
                next=$base/runs/g451_resume_${model}_$old_next
                verify "$parent" "G451_L13_EPOCH_VERIFIED $model"
                verify "$first" "G451_EPOCH_VERIFIED $model"
                verify "$next" "G451_RESUMED_VERIFIED $model"
                grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$parent/inputs.sha256"
                sha256sum "$parent"/{artifacts.sha256,checkpoint.sha256,capacity.json} \
                    "$first/artifacts.sha256" "$next/artifacts.sha256" >>parents.sha256
            done
            jobs=$left,$right,1801900,1801899,1802556,1802555
        else
            case $mode in
                plan-z49)
                    previous=z71
                    verify_reference z49
                    ;;
                plan-z59)
                    previous=z71
                    verify_reference z59
                    verify_reference z49
                    ;;
                plan-z49-tail)
                    previous=z59
                    verify_reference z49
                    ;;
                plan-z39|plan-z39-mid)
                    previous=z49
                    ;;
                plan-z*-tail)
                    previous=$label-mid
                    ;;
                plan-z*-continue)
                    previous=$label-part
                    if [[ $label == z49 ]]; then verify_reference z49; fi
                    ;;
                *)
                    [[ ( $# == 6 || $# == 7 ) && $6 =~ ^[1-9][0-9]*$ && $6 != "$4" && $6 != "$5" ]]
                    target=${label%-mid}
                    previous=$(py -c 'import sys; from g451_l13_history import LATE_PREDECESSORS; print(LATE_PREDECESSORS[sys.argv[1]])' "$target")
                    review=$base/analysis/g451_l13_${previous}_pair_$6
                    verify "$review" "G451_L13_${previous^^}_PAIR_VERIFIED"
                    review_rev=$rev
                    # The optional seventh argument is a completed L12/L13 measurement.
                    # Reuse the paused pair only after rechecking its recorded verdict.
                    if [[ $# == 7 ]]; then
                        for f in g451_l13_resume_guard g451_first_rar_observer g451_z49_registration; do
                            show "$f.py" >"$f.py"
                        done
                        py g451_l13_resume_guard.py "$base" "$stage" "$label" "$left" "$right" "$6" "$7" >joint-resume.json
                        read -r review_rev stopped_planner < <(py -c '
import json
record = json.load(open("joint-resume.json"))
print(record["native_revision"], record["stopped_planner"])')
                        resume_claim=$base/analysis/g451_l13_${target}_resume_$stopped_planner
                        cat joint-resume.sha256 >>parents.sha256
                        resume_products=(joint-resume.json joint-resume.sha256)
                    fi
                    grep -Fxq "$review_rev" "$review/revision.txt"
                    sha256sum "$review"/{COMPLETE,artifacts.sha256,rotation_review.json} >>parents.sha256
                    ;;
            esac
            if [[ -z $review ]]; then [[ $# == 5 ]]; fi
            for spec in "l:$left" "q:$right"; do
                IFS=: read -r model id <<<"$spec"
                ancestry=$(py g451_l13_history.py "$base/runs" "$previous" "$model" "$id")
                descendant=
                {
                    read -r number
                    [[ $number =~ ^[1-9][0-9]*$ && $number -ge 2 ]]
                    while read -r phase run; do
                        verify "$run" "G451_L13_${phase^^}_VERIFIED $model"
                        if [[ -n $descendant ]]; then
                            grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$descendant/inputs.sha256"
                        fi
                        sha256sum "$run"/{artifacts.sha256,checkpoint.sha256} >>parents.sha256
                        descendant=$run
                    done
                } <<<"$ancestry"
                grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$descendant/inputs.sha256"
                sha256sum "$descendant/capacity.json" >>parents.sha256
                output_number=$(printf '%05d' "$number")
                snapshots+=("$base/runs/g451_l13_${previous}_${model}_$id/output_$output_number/data_$output_number.h5")
            done
            jobs=$left,$right
        fi
        review_products=()
        if [[ -n $review ]]; then
            printf 'l13-%s %s %s\n' "$previous" "${snapshots[@]}" | cmp - "$review/snapshots.txt"
            cp "$review/rotation_review.json" .
            decision=$(py -c '
import json, math, sys
from g451_l13_history import EPOCHS
phase = sys.argv[1]
result = json.load(open("rotation_review.json"))
assert result["stage"] == "l13-" + phase
assert math.isclose(result["aexp"], EPOCHS[phase], rel_tol=1.e-11)
assert result["decision"] in {"continue_hydro", "compare_stellar_frame_curves"}
print(result["decision"])' "$previous")
            review_products=(rotation_review.json)
            if [[ $decision == compare_stellar_frame_curves ]]; then
                read -r projected_job <"$review/projected-job.txt"
                [[ $projected_job =~ ^[1-9][0-9]*$ && $projected_job != "$6" ]]
                projection=$base/analysis/g451_l13_${previous}_projected_$projected_job
                verify "$projection" "G451_L13_${previous^^}_PROJECTED_VERIFIED"
                grep -Fxq "$review_rev" "$projection/revision.txt"
                grep -Fxq "$(sha256sum "$review/artifacts.sha256")" "$projection/parents.sha256"
                cmp "$review/snapshots.txt" "$projection/snapshots.txt"
                cp "$projection/equal_acceleration.json" .
                sha256sum "$projection/"{COMPLETE,artifacts.sha256,equal_acceleration.json} >>parents.sha256
                matched=$(py - "$previous" <<'PY2'
import sys
from g451_l13_restart import projection_decision, read
from pathlib import Path

print(projection_decision(read(Path("equal_acceleration.json")), sys.argv[1]))
PY2
)
                printf '%s\n' "$matched" >acceleration_coverage.txt
                review_products+=(equal_acceleration.json acceleration_coverage.txt)
                if [[ $matched == outward_low_acceleration && -z $stopped_planner ]]; then
                    sha256sum --strict --status -c parents.sha256
                    sha256sum job.sbatch revision.txt parents.sha256 "${review_products[@]}" >artifacts.sha256
                    printf 'G451_L13_STELLAR_RAR_READY %s\n' "$previous" >COMPLETE
                    exit 0
                fi
            fi
        fi
        sacct -P --units=K -j "$jobs" \
            -o JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
        py g451_l13_restart.py "$mode" "$base" "$stage" "$left" "$right" >plan.json
        cat plan.json
        products=(plan.json l.nml q.nml "${review_products[@]}" "${resume_products[@]}")
        if py -c 'import json; raise SystemExit(not json.load(open("plan.json"))["ready"])'; then
            claim_resume
            output_label=$(py -c 'import json,sys; print(json.load(open("plan.json")).get("output_label", sys.argv[1]))' "$label")
            if [[ $output_label != "$label" ]]; then
                [[ $output_label == "$label-part" ]]
                label=$output_label
            fi
            kind=run
            if [[ $label != z71 ]]; then kind=run-$label; fi
            for model in l q; do
                read -r ranks mem hours < <(py -c '
import json, sys
p = json.load(open("plan.json"))["models"][sys.argv[1]]
print(p["ranks"], p["rank_gib"], p["requested_hours"])' "$model")
                job=$(submit "rar-g451-l13-$label-$model" "$SLURM_JOB_ID" --ntasks="$ranks" \
                    --mem-per-cpu="${mem}G" --time="${hours}:00:00" \
                    "$out/job.sbatch" "$rev" "$kind" "$SLURM_JOB_ID" "$model")
                printf '%s %s\n' "$model" "$job" >>children.txt
            done
            products+=(children.txt)
            marker=G451_L13_${label^^}_RUNS_SUBMITTED
            read -r _ l < <(sed -n '1p' children.txt)
            read -r _ q < <(sed -n '2p' children.txt)
            next=
            case $label in
                z71) next=z49; plan_mode=plan-z49 ;;
                z59) next=z49; plan_mode=plan-z49-tail ;;
                z49) next=z39; plan_mode=plan-z39 ;;
                *-mid) next=${label%-mid}; plan_mode=plan-$next-tail ;;
                *-part) next=${label%-part}; plan_mode=plan-$next-continue ;;
            esac
            if [[ -n $next ]]; then
                if submit "rar-g451-l13-$next-plan" "$SLURM_JOB_ID:$l:$q" \
                    "$out/job.sbatch" "$rev" "$plan_mode" "$stage" "$l" "$q" >"$next-planner.txt"; then
                    products+=("$next-planner.txt")
                else
                    printf 'Could not register the %s planner after %s and %s\n' "$next" "$l" "$q" >"$next-planner.failed"
                    cat "$next-planner.failed" >&2
                    products+=("$next-planner.failed")
                fi
            fi
            if [[ $label != z71 && $label != z59 && $label != *-mid && $label != *-part ]]; then
                show g451_l13_pair.sbatch >pair.sbatch
                products+=(pair.sbatch)
                if submit "rar-g451-l13-$label-pair" "$SLURM_JOB_ID:$l:$q" \
                    "$out/pair.sbatch" "$rev" "$stage" "$SLURM_JOB_ID" "$l" "$q" "$label" >"$label-analysis.txt"; then
                    products+=("$label-analysis.txt")
                else
                    echo "Could not register the L13 paired analysis after $l and $q" >"$label-analysis.failed"
                    cat "$label-analysis.failed" >&2
                    products+=("$label-analysis.failed")
                fi
            fi
        else
            marker=G451_L13_${label^^}_RESOURCE_REVIEW
            midpoint=
            case $mode in
                plan-z49) midpoint=z59 ;;
                plan-z0|plan-z[1-9]|plan-z[1-9][0-9])
                    midpoint=$(py -c 'import sys; from g451_l13_history import MIDPOINTS; print(MIDPOINTS.get(sys.argv[1], ""))' "$label")
                    ;;
            esac
            if [[ -n $midpoint ]] && py -c '
import json
p = json.load(open("plan.json"))
models = p["models"].values()
raise SystemExit(not (p["free_bytes"] > p["required_free_bytes"] and
                     all(m["passes_memory"] for m in models) and
                     any(not m["passes_time"] for m in models)))'; then
                if [[ $midpoint == z59 ]]; then verify_reference z59; fi
                mkdir intermediate
                ln -s ../accounting.psv intermediate/accounting.psv
                (cd intermediate
                 py "$out/g451_l13_restart.py" "plan-$midpoint" "$base" "$stage" "$left" "$right" >plan.json)
                products+=(intermediate/plan.json intermediate/l.nml intermediate/q.nml)
                if py -c 'import json; raise SystemExit(not json.load(open("intermediate/plan.json"))["ready"])'; then
                    claim_resume
                    if submit "rar-g451-l13-$midpoint-plan" "$SLURM_JOB_ID" \
                        "$out/job.sbatch" "$rev" "plan-$midpoint" "$stage" "$left" "$right" "${@:6}" >"$midpoint-planner.txt"; then
                        products+=("$midpoint-planner.txt")
                        if [[ -n $stopped_planner ]]; then cp "$midpoint-planner.txt" "$resume_claim/midpoint.txt"; fi
                        marker=G451_L13_${label^^}_INTERMEDIATE_PLANNER_SUBMITTED
                    else
                        printf 'Could not register the L13 %s checkpoint planner\n' "$midpoint" >"$midpoint-planner.failed"
                        cat "$midpoint-planner.failed" >&2
                        products+=("$midpoint-planner.failed")
                    fi
                fi
            fi
        fi
        sha256sum --strict --status -c parents.sha256
        sha256sum job.sbatch revision.txt *.py accounting.psv parents.sha256 "${products[@]}" >artifacts.sha256
        echo "$marker" >COMPLETE
        ;;
    run|run-z[0-9]*|run-l12-z[0-9]*)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && ( $4 == l || $4 == q ) ]]
        label=${mode#run-}
        level=13
        case $mode in
            run) label=z71 ;;
            run-l12-*) label=${mode#run-l12-}; level=12 ;;
        esac
        [[ $label =~ ^z(0|[1-9][0-9]?)(-(mid|part))?$ ]]
        planner=$base/analysis/g451_l${level}_${label%-part}_plan_$3 model=$4
        verify "$planner" "G451_L${level}_${label^^}_RUNS_SUBMITTED"
        grep -Fxq "$model $SLURM_JOB_ID" "$planner/children.txt"
        cmp "$0" "$planner/job.sbatch"
        test "$rev" = "$(cat "$planner/revision.txt")"
        out=$base/runs/g451_l${level}_${label}_${model}_$SLURM_JOB_ID
        init
        py - "$planner/plan.json" "$model" "$label" <<'PY' >policy.json
import json
from pathlib import Path
import shutil
import sys

plan = json.loads(Path(sys.argv[1]).read_text())
assert plan["ready"] and plan.get("output_label", sys.argv[3]) == sys.argv[3]
free = shutil.disk_usage(".").free
if free <= plan["required_free_bytes"]:
    raise ValueError("Insufficient space for the planned G451 pair")
record = dict(plan["models"][sys.argv[2]], namelist=str(Path("effective.nml").resolve()),
              free_bytes_at_launch=free, required_free_bytes=plan["required_free_bytes"])
print(json.dumps(record, indent=2, allow_nan=False))
PY
        cat policy.json
        read -r parent ranks memory_per_node memory_per_rank aim cdm input output parent_marker < <(py -c '
import json
p = json.load(open("policy.json"))
print(p["parent"], p["ranks"], p["node_gib"], p["rank_gib"], format(p["scheduled_aout"], ".17g"),
      p["expected_cdm"], format(p["input_number"], "05d"), format(p["output_number"], "05d"),
      p["parent_marker"])
')
        test "$SLURM_NTASKS" = "$ranks"
        if [[ $level == 13 && -z ${SLURM_MEM_PER_CPU:-} ]]; then
            test "$SLURM_NTASKS_PER_NODE" = 16
            test "$SLURM_MEM_PER_NODE" = "$((1024*memory_per_node))"
        else
            test "$SLURM_MEM_PER_CPU" = "$((1024*memory_per_rank))"
        fi
        verify "$parent" "$parent_marker"
        (cd "$parent"; sha256sum --strict --status -c inputs.sha256 logs.sha256 checkpoint.sha256)
        sha256sum --strict --status -c "$planner/parents.sha256"
        cp "$planner/$model.nml" effective.nml
        binary=$parent/ramses_final3d
        binary_proof=()
        if [[ $model == l ]]; then
            # Both resolutions read GRAFIC with the capped initializer. Its
            # HDF5 reader loses the CDM count. Use the tested restart build
            # from the first HDF5 input onwards, including split intervals.
            show g451_lcdm_restart.sha256 >g451_lcdm_restart.sha256
            (cd "$base/builds"; sha256sum --strict --status -c "$out/g451_lcdm_restart.sha256")
            initial=$base/builds/g451_capped_reader_l_1911552
            release=$base/builds/g451_live_reader_l_1897471
            verify "$release" G451_LIVE_BUILT_l
            (cd "$release"; sha256sum --strict --status -c binary.sha256 parents.sha256)
            binary=$release/source/bin/ramses_final3d
            if [[ $parent_marker == "G451_L${level}_EPOCH_VERIFIED l" ]]; then
                cmp "$parent/ramses_final3d" "$initial/source/bin/ramses_final3d"
            else
                cmp "$parent/ramses_final3d" "$binary"
                cmp "$parent/g451_lcdm_restart.sha256" g451_lcdm_restart.sha256
            fi
            LC_ALL=C grep -aFq RAR_LCDM_RESTORED_DM_V1 "$binary"
            binary_proof=(g451_lcdm_restart.sha256)
        elif [[ $parent_marker == "G451_L13_EPOCH_VERIFIED q" ]]; then
            for variant in birth_sync cooling; do
                case $variant in
                    birth_sync) release=$base/builds/g451_l13_q_birth_sync_1916390 ;;
                    cooling) release=$base/builds/g451_l13_q_cooling_1915893 ;;
                esac
                proof=${variant}_binary.sha256
                show "g451_l13_q_$variant.sha256" >"$proof"
                if (cd "$release" && sha256sum --strict --status -c "$out/$proof" parents.sha256) &&
                   (cd "$parent" && sha256sum --strict --status -c "$release/baseline.sha256"); then
                    binary=$release/ramses_final3d
                    binary_proof=("$proof")
                    break
                fi
                printf 'QUMOND release failed its hash check %s\n' "$release" >&2
            done
        fi
        cp "$binary" ramses_final3d
        cmp ramses_final3d "$binary"
        printf 'Restart executable %s\n' "$binary"
        cp "$parent"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
        modules
        transport=$(py - <<'PY'
import json
from pathlib import Path

from g451_l13_restart import setting

policy = json.loads(Path("policy.json").read_text())
expected = policy["hydro_transport"]
deck = Path("effective.nml").read_text()
assert [setting(deck, key) for key in ("riemann", "slope_type")] == expected
assert int(setting(deck, "nsinkmax")) == policy["sink_capacity"]
if policy.get("nparttot") is not None:
    assert int(setting(deck, "nparttot")) == policy["nparttot"]
    assert setting(deck, "npartmax_auto") == ".false."
print("llf_sonic_minmod" if expected == ["'llf'", "9"] else "hllc_minmod")
PY
)
        if [[ $transport == llf_sonic_minmod ]]; then
            LC_ALL=C grep -aFq RAR_SONIC_SLOPE_V1 ramses_final3d
        fi
        show zoom_resume.py >zoom_resume.py
        git -C "$repo" show "$rev:patch/lagRamses/aux/validate_smbh_capture_ledger.py" \
            >validate_smbh_capture_ledger.py
        if [[ $parent_marker == "G451_L${level}_EPOCH_VERIFIED $model" ]]; then
            cp "$parent/runtime.sh" zoom_hydro_runtime.sh
        else
            cp "$parent/zoom_hydro_runtime.sh" .
        fi
        py - "$parent" "$level" >restart_directories.json <<'PY'
import json
from pathlib import Path
import sys
from g451_l13_history import link_restart_inputs

print(json.dumps(link_restart_inputs(Path(sys.argv[1]), Path.cwd(), int(sys.argv[2])), indent=2))
PY
        prior=output_$input
        destination=output_$output
        mkdir "$prior"
        for field in COMPLETE "info_$input.txt" "data_$input.h5" "header_$input.txt"; do
            ln -s "$parent/$prior/$field" "$prior/$field"
        done
        if [[ -f "$parent/$prior/POISSON_PHI_VALID" ]]; then
            grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$parent/$prior/POISSON_PHI_VALID"
            ln -s "$parent/$prior/POISSON_PHI_VALID" "$prior/"
        fi
        sha256sum job.sbatch revision.txt effective.nml policy.json restart_directories.json ramses_final3d *.py ssp/* \
            zoom_hydro_runtime.sh "$planner/artifacts.sha256" "$parent/checkpoint.sha256" \
            "${binary_proof[@]}" >inputs.sha256
        source zoom_hydro_runtime.sh
        export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
        srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
            --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
        shopt -s nullglob
        logs=(rank_*.log); outputs=(output_[0-9]*); backups=(backup_*)
        test "${#logs[@]}" = "$ranks"
        test "${outputs[*]}" = "$prior $destination"
        test "${#backups[@]}" = 0
        grep -Fq 'Run completed' rank_0.log
        grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
        if [[ $transport == llf_sonic_minmod ]]; then
            grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' rank_0.log
        fi
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|Increase nsinkmax|Increase npartmax|Invalid sequential sink count or capacity|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
            exit 1
        fi
        if [[ $model == l ]]; then
            grep -Fq 'FFT direct solve DONE' rank_0.log
            grep -Eq "RAR_LCDM_RESTORED_DM_V1 +$cdm *$" rank_0.log
        else
            grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
        fi
        py zoom_resume.py compare "$model" "$parent" "$prior/data_$input.h5" --reader-ranks "$ranks" >overlap.json
        next=$destination/data_$output.h5
        py zoom_epoch.py measure "$model" "$next" --cap 20 --fixed-epoch --target "$aim" >summary.json
        py g451_l13_restart.py audit "$model" "$parent" "$next" policy.json >population.json
        sha256sum --strict --status -c inputs.sha256
        sha256sum "${logs[@]}" >logs.sha256
        sha256sum "$destination"/{COMPLETE,"info_$output.txt","header_$output.txt","data_$output.h5"} >checkpoint.sha256
        capture_files=()
        if [[ -f smbh_capture_ledger_v1.jsonl ]]; then capture_files+=(smbh_capture_ledger_v1.jsonl); fi
        sha256sum job.sbatch revision.txt policy.json inputs.sha256 overlap.json summary.json \
            population.json logs.sha256 checkpoint.sha256 "${capture_files[@]}" >artifacts.sha256
        echo "G451_L${level}_${label^^}_VERIFIED $model" >COMPLETE
        ;;
    *) exit 2 ;;
esac
