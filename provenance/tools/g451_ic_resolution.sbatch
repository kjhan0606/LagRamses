#!/bin/bash
#SBATCH --job-name=rar-g451-ic-resolution
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_resolution_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 mode=$2 id=${SLURM_JOB_ID:?}
late_epoch='z(39|29|24|19|14|9|7|4|3|2|1|0)'
fixed_epoch_register="^register-(z49|$late_epoch)$"
[[ $rev =~ ^[0-9a-f]{40}$ && $mode =~ ^((register|compare|replay)(-z(71|49))?|(register|compare)-$late_epoch|register-l12-z39|register-first-rar)$ ]]
if [[ ! $mode =~ $fixed_epoch_register && $mode != register-l12-z39 && $mode != register-first-rar ]]; then
    for job in "${@:3}"; do [[ $job =~ ^[1-9][0-9]*$ ]]; done
fi
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_ic_resolution.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ /home/kjhan/miniconda3/bin/python -sB "$@"; }
out=$base/analysis/g451_ic_resolution_${mode}_$id
mkdir "$out"; cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt

analysis_dependencies(){
    py - "$id" "$@" <<'PY'
import os
import subprocess
import sys

registrar, *children = sys.argv[1:]
assert children and len(set([registrar, *children])) == len(children) + 1
accounting = subprocess.check_output(
    ["sacct", "-XnP", "-j", ",".join(children), "-o", "JobID,State,ExitCode"], text=True)
recorded = {job: (state, status) for job, state, status in
            (row.split("|") for row in accounting.splitlines())}
live = set(subprocess.check_output(
    ["squeue", "-h", "-u", os.environ["USER"], "-o", "%i"], text=True).splitlines())
waiting = [registrar]
for job in children:
    if recorded.get(job) == ("COMPLETED", "0:0"):
        continue
    if job not in live:
        raise ValueError(f"Prerequisite {job} has no successful or live Slurm record")
    waiting.append(job)
print(":".join(waiting))
PY
}

registrar_products=()
submit_checked(){
    local claim=$1 receipt=$2 check=$3 error=$4 child
    shift 4
    sbatch --test-only "$@" >"$check" 2>&1 || return 1
    mkdir "$claim" || return 1
    echo "$id" >"$claim/registrar" || return 1
    child=$(sbatch --parsable "$@" 2>"$error") || return 1
    child=${child%%;*}
    [[ $child =~ ^[1-9][0-9]*$ ]] || return 1
    printf '%s\n' "$child" >"$claim/analysis_job" || return 1
    printf '%s\n' "$child" >"$receipt"
}

submit_comparison(){
    local claim=$1 marker=$2
    shift 2
    submit_checked "$claim" analysis_job.txt scheduler_check.txt submission.err "$@"
    sha256sum job.sbatch revision.txt parents.sha256 prerequisites.txt \
        scheduler_check.txt analysis_job.txt "${registrar_products[@]}" >artifacts.sha256
    echo "$marker" >COMPLETE
}

if [[ $mode == register-first-rar ]]; then
    [[ ( $# == 5 || $# == 7 ) && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
    for job in "$3" "$4" "$5"; do [[ $job =~ ^[1-9][0-9]*$ ]]; done
    first_stage=$3 high_start=$4 low_registrar=$5
    resumed_search=("${@:6}")
    for f in g451_first_rar g451_z49_registration g451_l13_history; do
        show "tools/$f.py" >"$f.py"
    done
    select_first_rar(){
        py g451_first_rar.py "$base" "$id" "$first_stage" "$high_start" "$low_registrar" "${resumed_search[@]}" >prerequisites.txt
        read -r -a action <prerequisites.txt
        sha256sum --strict --status -c parents.sha256
    }
    select_first_rar
    if [[ ${action[0]} == follow ]]; then
        dependencies=$(analysis_dependencies "${action[1]}")
        if [[ $dependencies == "$id" ]]; then select_first_rar; fi
    fi
    registrar_products=(g451_first_rar.py g451_z49_registration.py g451_l13_history.py first-rar.json)
    # Schedule the ΛCDM check once for the first successful projected comparison.
    py -c '
import json
candidate = json.load(open("first-rar.json"))["stellar_clock"]
if candidate:
    print(candidate["pair_job"], candidate["lcdm_writer"], candidate["projected_job"])
' >stellar-clock-candidate.txt
    if [[ -s stellar-clock-candidate.txt ]]; then
        register_stellar_clock(){
            local pair writer projected dependencies claim
            read -r pair writer projected <stellar-clock-candidate.txt || return 1
            [[ $pair:$writer:$projected =~ ^[1-9][0-9]*:[1-9][0-9]*:[1-9][0-9]*$ ]] || return 1
            claim=$base/analysis/g451_stellar_clock_$projected
            if [[ -f $claim/analysis_job ]]; then
                cp "$claim/analysis_job" stellar-clock-job.txt
                return
            fi
            dependencies=$(analysis_dependencies "$pair" "$writer" "$projected") || return 1
            show tools/g451_l13_clock_first.sbatch >stellar-clock.sbatch || return 1
            submit_checked "$claim" stellar-clock-job.txt stellar-clock-preflight.log stellar-clock-submission.err \
                --no-requeue --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name=rar-g451-l13-stellar-clock-stage --partition=normal,normal1,normal2 \
                --ntasks=1 --cpus-per-task=2 --mem=12G --time=00:40:00 --nice=100 \
                "$out/stellar-clock.sbatch" "$rev" stage-stellar "$pair" "$writer" 1915621
        }
        if ! register_stellar_clock >stellar-clock-registration.log 2>&1; then
            echo "Could not register the supplemental stellar force timing check." | tee -a stellar-clock-registration.log >&2
        fi
        for product in stellar-clock.sbatch stellar-clock-{candidate.txt,registration.log,preflight.log,submission.err,job.txt}; do
            if [[ -f $product ]]; then registrar_products+=("$product"); fi
        done
    fi
    case ${action[0]} in
        follow)
            waiting=${action[1]}
            dependencies=$(analysis_dependencies "$waiting")
            if [[ $dependencies == "$id" ]]; then
                echo "Completed G451 prerequisite $waiting has no verified result."
                exit 1
            fi
            submit_comparison "$base/analysis/g451_first_rar_wait_${3}_$waiting" \
                G451_FIRST_RAR_FOLLOWS_ANALYSIS \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name=rar-g451-ic-resolution-first-rar --partition=normal,normal1,normal2 \
                --ntasks=1 --cpus-per-task=1 --mem=2G --time=00:10:00 --nice=100 \
                "$out/job.sbatch" "$rev" "$mode" "${@:3}"
            ;;
        register|register-from-l12)
            if [[ ${action[0]} == register ]]; then
                read -r _ target lower higher projected <prerequisites.txt
                lower_kind=l12-z29
            else
                read -r _ target lower_kind lower higher projected <prerequisites.txt
            fi
            dependencies=$(analysis_dependencies "$lower" "$higher" "$projected")
            submit_comparison "$base/analysis/g451_first_rar_epoch_${3}_$target" \
                G451_FIRST_RAR_COMPARISON_REGISTERED \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name="rar-g451-ic-resolution-$target-register" --partition=normal,normal1,normal2 \
                --ntasks=1 --cpus-per-task=1 --mem=2G --time=00:10:00 --nice=100 \
                "$out/job.sbatch" "$rev" "register-$target" "$3" "$lower_kind" "$lower" "l13-$target" "$higher"
            ;;
        already-registered|resource-review|no-comparable-epoch)
            sha256sum job.sbatch revision.txt parents.sha256 prerequisites.txt \
                "${registrar_products[@]}" >artifacts.sha256
            echo G451_FIRST_RAR_REVIEW_VERIFIED >COMPLETE
            ;;
        *) exit 2 ;;
    esac
    exit 0
fi

if [[ $mode == register ]]; then
    [[ $# == 6 && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
    parent=$base/analysis/g451_l13_continue_$3
    (cd "$parent"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$parent"/{COMPLETE,artifacts.sha256} >parents.sha256
    if grep -Fxq G451_L13_EPOCHS_RESOURCE_REVIEW "$parent/COMPLETE"; then
        cp "$parent/plan.json" .
        sha256sum job.sbatch revision.txt parents.sha256 plan.json >artifacts.sha256
        echo G451_IC_RESOLUTION_AWAITS_L13_OUTPUTS >COMPLETE
        exit 0
    fi
    grep -Fxq G451_L13_EPOCHS_SUBMITTED "$parent/COMPLETE"
    py - "$parent/children.jsonl" "$4" >children.txt <<'PY'
import json
from pathlib import Path
import re
import sys

path, stage = sys.argv[1:]
rows = [json.loads(row) for row in Path(path).read_text().splitlines()]
jobs = {row["model"]: row["job"] for row in rows}
assert len(rows) == 2 and set(jobs) == {"l", "q"}
for row in rows:
    assert re.fullmatch(r"[1-9][0-9]*", row["job"])
    assert row["command"][-6:-2] == [row["model"], "g451", stage, "l13_epoch"]
print(jobs["l"], jobs["q"])
PY
    read -r high_l high_q <children.txt
    [[ $(printf '%s\n' "$id" "$4" "$5" "$6" "$high_l" "$high_q" | sort -u | wc -l) == 6 ]]
    dependencies=$(analysis_dependencies "$5" "$6" "$high_l" "$high_q")
    printf '%s %s %s\n' "$high_l" "$high_q" "$dependencies" >prerequisites.txt
    submit_comparison "$base/analysis/g451_ic_resolution_from_$3" G451_IC_RESOLUTION_SUBMITTED \
        --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
        --job-name=rar-g451-ic-resolution-compare --partition=normal1 --ntasks=1 \
        --cpus-per-task=2 --mem=12G --time=00:30:00 \
        "$out/job.sbatch" "$rev" compare "$4" "$5" "$6" "$high_l" "$high_q"
    exit 0
fi

if [[ $mode =~ $fixed_epoch_register || $mode == register-l12-z39 ]]; then
    [[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
    case $mode in
        register-z[0-9]*)
            [[ $# == 7 ]]
            target=${mode#register-}
            refs=4
            name=rar-g451-ic-resolution-$target-register
            follow_marker=G451_IC_RESOLUTION_${target^^}_FOLLOWS_RESTART
            ;;
        register-l12-z39)
            [[ $# == 5 ]]
            target=z49
            refs=2
            name=rar-g451-l12-z39-register
            follow_marker=G451_L12_Z39_FOLLOWS_Z49_PLANNER
            ;;
    esac
    show tools/g451_z49_registration.py >g451_z49_registration.py
    show tools/g451_l13_history.py >g451_l13_history.py
    py g451_z49_registration.py "$base" "$target" "$id" "${@:3}" >prerequisites.txt
    sha256sum --strict --status -c parents.sha256
    registrar_products=(g451_z49_registration.py g451_l13_history.py z49-registration.json)
    read -r -a action <prerequisites.txt
    case ${action[0]} in
        earlier-science-epoch)
            [[ $target =~ ^$late_epoch$ && $target != z39 ]]
            sha256sum job.sbatch revision.txt parents.sha256 prerequisites.txt \
                "${registrar_products[@]}" >artifacts.sha256
            echo "G451_IC_RESOLUTION_${target^^}_EARLIER_SCIENCE_EPOCH" >COMPLETE
            ;;
        resource-review)
            sha256sum job.sbatch revision.txt parents.sha256 prerequisites.txt \
                "${registrar_products[@]}" >artifacts.sha256
            echo "G451_IC_RESOLUTION_AWAITS_${target^^}_OUTPUTS" >COMPLETE
            ;;
        follow)
            resume=("${action[@]:1:refs}")
            dependencies=$(analysis_dependencies "${action[@]:1+refs}")
            printf '%s\n' "$dependencies" >dependency.txt
            registrar_products+=(dependency.txt)
            claim=$base/analysis/g451_${mode#register-}_wait_${3}_${resume[1]}
            if [[ $refs == 4 ]]; then claim+=_${resume[3]}; fi
            submit_comparison "$claim" "$follow_marker" \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name="$name" --partition=normal,normal1,normal2 --ntasks=1 \
                --cpus-per-task=1 --mem=2G --time=00:10:00 --nice=100 \
                "$out/job.sbatch" "$rev" "$mode" "$3" "${resume[@]}"
            ;;
        advance)
            [[ $mode == register-l12-z39 && ${#action[@]} == 4 ]]
            read -r _ origin low_l low_q <prerequisites.txt
            dependencies=$(analysis_dependencies "$low_l" "$low_q")
            printf '%s\n' "$dependencies" >dependency.txt
            show tools/g451_l13_restart.sbatch >restart.sbatch
            registrar_products+=(dependency.txt restart.sbatch)
            claim=$base/analysis/g451_l12_z39_from_${3}_$origin
            submit_comparison "$claim" G451_L12_Z39_PLANNER_SUBMITTED \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name=rar-g451-l12-z39-plan --partition=normal,normal1,normal2 --ntasks=1 \
                --cpus-per-task=1 --mem-per-cpu=4G --time=00:20:00 --nice=100 --chdir="$out" \
                "$out/restart.sbatch" "$rev" plan-l12-z39 "$3" "$low_l" "$low_q" "$origin"
            ;;
        advance-resolution)
            [[ $target =~ ^$late_epoch$ && $target != z39 && ${#action[@]} == 5 ]]
            read -r _ origin low_l low_q high_plan <prerequisites.txt
            origin_epoch=$(py -c 'import json; print(json.load(open("z49-registration.json"))["l12"]["kind"].removeprefix("l12-"))')
            dependencies=$(analysis_dependencies "$low_l" "$low_q")
            printf '%s\n' "$dependencies" >dependency.txt
            show tools/g451_l13_restart.sbatch >restart.sbatch
            claim=$base/analysis/g451_l12_${target}_from_${3}_$origin
            submit_checked "$claim" l12-planner.txt l12-scheduler.txt l12-submission.err \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name="rar-g451-l12-$target-plan" --partition=normal,normal1,normal2 --ntasks=1 \
                --cpus-per-task=1 --mem-per-cpu=4G --time=00:20:00 --nice=100 --chdir="$out" \
                "$out/restart.sbatch" "$rev" "plan-l12-$target" "$3" "$low_l" "$low_q" "$origin" "$origin_epoch"
            read -r low_plan <l12-planner.txt
            registrar_products+=(dependency.txt restart.sbatch l12-planner.txt l12-scheduler.txt)
            submit_comparison "$base/analysis/g451_${target}_wait_${3}_${low_plan}_${high_plan}" \
                "G451_IC_RESOLUTION_${target^^}_L12_SUBMITTED" \
                --kill-on-invalid-dep=yes --dependency="afterok:$id:$low_plan" \
                --job-name="$name" --partition=normal,normal1,normal2 --ntasks=1 \
                --cpus-per-task=1 --mem=2G --time=00:10:00 --nice=100 \
                "$out/job.sbatch" "$rev" "$mode" "$3" "l12-$target" "$low_plan" "l13-$target" "$high_plan"
            ;;
        compare)
            [[ $mode == "register-$target" ]]
            children=("${action[@]:1}")
            dependencies=$(analysis_dependencies "${children[@]}")
            printf '%s\n' "$dependencies" >dependency.txt
            registrar_products+=(dependency.txt)
            claim=$base/analysis/g451_ic_resolution_${target}_from_${children[0]}_${children[1]}_${children[2]}_${children[3]}
            memory=12G wall=01:00:00
            if [[ $target =~ ^(z49|$late_epoch)$ ]]; then memory=16G wall=02:00:00; fi
            submit_comparison "$claim" "G451_IC_RESOLUTION_${target^^}_SUBMITTED" \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name="rar-g451-ic-resolution-$target-compare" --partition=normal,normal1,normal2 --ntasks=1 \
                --cpus-per-task=2 --mem="$memory" --time="$wall" --nice=100 \
                "$out/job.sbatch" "$rev" "compare-$target" "$3" "${children[@]}"
            ;;
        *) exit 2 ;;
    esac
    exit 0
fi

if [[ $mode == register-z71 ]]; then
    [[ $# == 5 && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 && $4 != "$5" ]]
    staged=$base/initial_conditions/g451_reader_inputs_$3
    low=$base/analysis/g451_l12_z71_plan_$4
    high=$base/analysis/g451_l13_z71_plan_$5
    (cd "$staged"; grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$staged/artifacts.sha256" "$low/"{COMPLETE,artifacts.sha256} \
        "$high/"{COMPLETE,artifacts.sha256} >parents.sha256
    children=()
    for spec in "12:$low" "13:$high"; do
        IFS=: read -r level planner <<<"$spec"
        (cd "$planner"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256)
        grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$planner/parents.sha256"
        if grep -Fxq "G451_L${level}_Z71_RESOURCE_REVIEW" "$planner/COMPLETE"; then
            cp "$planner/plan.json" "l$level-plan.json"
            sha256sum job.sbatch revision.txt parents.sha256 "l$level-plan.json" >artifacts.sha256
            echo G451_IC_RESOLUTION_AWAITS_Z71_OUTPUTS >COMPLETE
            exit 0
        fi
        if [[ $level == 13 ]] && grep -Fxq G451_L13_Z71-PART_RUNS_SUBMITTED "$planner/COMPLETE"; then
            read -r successor <"$planner/z71-planner.txt"
            [[ $successor =~ ^[1-9][0-9]*$ && $successor != "$4" && $successor != "$5" ]]
            dependencies=$(analysis_dependencies "$successor")
            printf '%s\n' "$3" "$4" "$5" "$successor" "$dependencies" >prerequisites.txt
            submit_comparison "$base/analysis/g451_ic_resolution_z71_from_${4}_$5" G451_IC_RESOLUTION_Z71_FOLLOWS_RESTART \
                --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
                --job-name=rar-g451-ic-resolution-z71-register --partition=normal --ntasks=1 \
                --cpus-per-task=1 --mem=2G --time=00:10:00 \
                "$out/job.sbatch" "$rev" register-z71 "$3" "$4" "$successor"
            exit 0
        fi
        grep -Fxq "G451_L${level}_Z71_RUNS_SUBMITTED" "$planner/COMPLETE"
        mapfile -t rows <"$planner/children.txt"
        [[ ${#rows[@]} == 2 && ${rows[0]} =~ ^l[[:blank:]][1-9][0-9]*$ \
            && ${rows[1]} =~ ^q[[:blank:]][1-9][0-9]*$ ]]
        children+=("${rows[0]:2}" "${rows[1]:2}")
    done
    dependencies=$(analysis_dependencies "${children[@]}")
    printf '%s\n' "$3" "${children[@]}" "$dependencies" >prerequisites.txt
    submit_comparison "$base/analysis/g451_ic_resolution_z71_from_${4}_$5" G451_IC_RESOLUTION_Z71_SUBMITTED \
        --kill-on-invalid-dep=yes --dependency="afterok:$dependencies" \
        --job-name=rar-g451-ic-resolution-z71-compare --partition=normal,normal1,normal2 --ntasks=1 \
        --cpus-per-task=2 --mem=12G --time=01:00:00 \
        "$out/job.sbatch" "$rev" compare-z71 "$3" "${children[@]}"
    exit 0
fi

[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
extras=()
if [[ $mode == compare* ]]; then
    [[ $# == 7 && $(printf '%s\n' "${@:3}" | sort -u | wc -l) == 5 ]]
    staged=$base/initial_conditions/g451_reader_inputs_$3
    (cd "$staged"; grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    if [[ $mode != compare ]]; then
        phase=${mode#compare-}
        show tools/g451_l13_q_cooling.sha256 >g451_l13_q_cooling.sha256
        show tools/g451_l13_q_birth_sync.sha256 >g451_l13_q_birth_sync.sha256
        show tools/g451_lcdm_restart.sha256 >g451_lcdm_restart.sha256
        extras+=(g451_l13_q_cooling.sha256 g451_l13_q_birth_sync.sha256 g451_lcdm_restart.sha256)
    else
        phase=epoch
    fi
    runs=("$base/runs/g451_l12_${phase}_l_$4" "$base/runs/g451_l13_${phase}_l_$6"
          "$base/runs/g451_l12_${phase}_q_$5" "$base/runs/g451_l13_${phase}_q_$7")
    if [[ $mode == compare ]]; then
        for high in "${runs[1]}" "${runs[3]}"; do
            grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$high/inputs.sha256"
        done
    fi
    sha256sum "$staged"/{COMPLETE,artifacts.sha256} >initial_inputs.sha256
else
    [[ $# == 2 ]]
    staged=unused
    case $mode in
        replay-z49)
            left=$base/runs/g451_step621_l_1804836
            right=$base/runs/g451_step621_q_1804835
            ;;
        replay-z71)
            left=$base/runs/g451_resume_l_1802556
            right=$base/runs/g451_resume_q_1802555
            ;;
        replay)
            left=$base/runs/g451_epoch_l_1801900
            right=$base/runs/g451_epoch_q_1801899
            ;;
        *) exit 2 ;;
    esac
    runs=("$left" "$left" "$right" "$right")
    sha256sum "$left"/{COMPLETE,checkpoint.sha256} \
        "$right"/{COMPLETE,checkpoint.sha256} >initial_inputs.sha256
fi
for name in g451_ic_resolution g451_l13_history g451_region_history g451_radial_flow zoom_inner_spin zoom_paired_ages \
    lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
if [[ $mode =~ ^compare-(z49|$late_epoch)$ ]]; then
    for name in g451_equal_acceleration g451_rar_epoch g451_rotation_extent g451_rar zoom_stellar_groups rar_zoom_matched_rar rar_zoom_source \
        rar_zoom_force_convergence rar_zoom_equal_gbar rar_zoom_field_split rar_zoom_spherical \
        rar_zoom_birth_annuli analyze_qumond_spherical_reference ngc2403_cpu512_radial_holdout \
        lcdm_zoom_halo_particles; do
        show "tools/$name.py" >"$name.py"
    done
fi
catalogue=results/g451_region_history_1860287
show "$catalogue/parent_cells.csv.gz" >parent_cells.csv.gz
show "$catalogue/artifacts.sha256" | awk '$2=="parent_cells.csv.gz"' | sha256sum --strict --status -c -
printf '%s\n' "${runs[@]}" >runs.txt
printf '%s\n' "Read-only checkpoint comparison. Zero simulation outputs or backups."
py g451_ic_resolution.py "$mode" "$staged" "${runs[@]}"
sha256sum job.sbatch revision.txt initial_inputs.sha256 runs.txt ./*.py \
    parent_cells.csv.gz comparison.json "${extras[@]}" >artifacts.sha256
printf 'G451_IC_RESOLUTION_VERIFIED %s\n' "$mode" >COMPLETE
