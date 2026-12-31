#!/bin/bash
#SBATCH --job-name=rar-g451-l13-z71
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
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
             g451_writer g451_resources zoom_epoch peak_qpp_p3_epoch ramses_snapshot_units; do
        show "$f.py" >"$f.py"
    done
}
submit(){
    local name=$1 depends=$2
    shift 2
    local job
    job=$(sbatch --parsable --no-requeue --kill-on-invalid-dep=yes --job-name="$name" \
          --dependency="afterok:$depends" "$@")
    job=${job%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]]
    printf '%s\n' "$job"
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
    plan)
        [[ $# == 5 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ && $5 =~ ^[1-9][0-9]*$ && $4 != "$5" ]]
        stage=$3 left=$4 right=$5
        staged=$base/initial_conditions/g451_reader_inputs_$stage
        out=$base/analysis/g451_l13_z71_plan_$SLURM_JOB_ID
        init
        verify "$staged" G451_PAIRED_READER_INPUTS_VERIFIED
        sha256sum "$staged/artifacts.sha256" >parents.sha256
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
        modules
        sacct -P --units=K -j "$left,$right,1801900,1801899,1802556,1802555" \
            -o JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
        py g451_l13_restart.py plan "$base" "$stage" "$left" "$right" >plan.json
        cat plan.json
        products=(plan.json l.nml q.nml)
        if py -c 'import json; raise SystemExit(not json.load(open("plan.json"))["ready"])'; then
            for model in l q; do
                read -r ranks mem hours < <(py -c '
import json, sys
p = json.load(open("plan.json"))["models"][sys.argv[1]]
print(p["ranks"], p["node_gib"], p["requested_hours"])' "$model")
                job=$(submit "rar-g451-l13-z71-$model" "$SLURM_JOB_ID" --ntasks="$ranks" \
                    --ntasks-per-node=16 --mem="${mem}G" --time="${hours}:00:00" \
                    "$out/job.sbatch" "$rev" run "$SLURM_JOB_ID" "$model")
                printf '%s %s\n' "$model" "$job" >>children.txt
            done
            products+=(children.txt)
            marker=G451_L13_Z71_RUNS_SUBMITTED
        else
            marker=G451_L13_Z71_RESOURCE_REVIEW
        fi
        sha256sum --strict --status -c parents.sha256
        sha256sum job.sbatch revision.txt *.py accounting.psv parents.sha256 "${products[@]}" >artifacts.sha256
        echo "$marker" >COMPLETE
        ;;
    run)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && ( $4 == l || $4 == q ) ]]
        planner=$base/analysis/g451_l13_z71_plan_$3 model=$4
        verify "$planner" G451_L13_Z71_RUNS_SUBMITTED
        grep -Fxq "$model $SLURM_JOB_ID" "$planner/children.txt"
        cmp "$0" "$planner/job.sbatch"
        test "$rev" = "$(cat "$planner/revision.txt")"
        out=$base/runs/g451_l13_z71_${model}_$SLURM_JOB_ID
        init
        py - "$planner/plan.json" "$model" <<'PY' >policy.json
import json
from pathlib import Path
import shutil
import sys

plan = json.loads(Path(sys.argv[1]).read_text())
assert plan["ready"]
free = shutil.disk_usage(".").free
if free <= plan["required_free_bytes"]:
    raise ValueError("Insufficient space for the planned L13 pair")
record = dict(plan["models"][sys.argv[2]], namelist=str(Path("effective.nml").resolve()),
              free_bytes_at_launch=free, required_free_bytes=plan["required_free_bytes"])
print(json.dumps(record, indent=2, allow_nan=False))
PY
        cat policy.json
        read -r parent ranks mem aim cdm < <(py -c '
import json
p = json.load(open("policy.json"))
print(p["parent"], p["ranks"], p["node_gib"], format(p["scheduled_aout"], ".17g"), p["expected_cdm"])
')
        test "$SLURM_NTASKS" = "$ranks"
        test "$SLURM_NTASKS_PER_NODE" = 16
        test "$SLURM_MEM_PER_NODE" = "$((1024*mem))"
        verify "$parent" "G451_L13_EPOCH_VERIFIED $model"
        (cd "$parent"; sha256sum --strict --status -c inputs.sha256 logs.sha256 checkpoint.sha256)
        sha256sum --strict --status -c "$planner/parents.sha256"
        cp "$planner/$model.nml" effective.nml
        cp "$parent"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
        cmp ramses_final3d "$parent/ramses_final3d"
        modules
        show zoom_resume.py >zoom_resume.py
        cp "$parent/runtime.sh" zoom_hydro_runtime.sh
        for dir in ic{8..13} ssp; do ln -s "$parent/$dir" .; done
        mkdir output_00001
        for field in COMPLETE info_00001.txt data_00001.h5 header_00001.txt; do
            ln -s "$parent/output_00001/$field" "output_00001/$field"
        done
        if [[ -f "$parent/output_00001/POISSON_PHI_VALID" ]]; then
            grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$parent/output_00001/POISSON_PHI_VALID"
            ln -s "$parent/output_00001/POISSON_PHI_VALID" output_00001/
        fi
        sha256sum job.sbatch revision.txt effective.nml policy.json ramses_final3d *.py ssp/* \
            zoom_hydro_runtime.sh "$planner/artifacts.sha256" "$parent/checkpoint.sha256" >inputs.sha256
        source zoom_hydro_runtime.sh
        export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
        srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
            --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
        shopt -s nullglob
        logs=(rank_*.log); outputs=(output_[0-9]*); backups=(backup_*)
        test "${#logs[@]}" = "$ranks"
        test "${outputs[*]}" = "output_00001 output_00002"
        test "${#backups[@]}" = 0
        grep -Fq 'Run completed' rank_0.log
        grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
            exit 1
        fi
        if [[ $model == l ]]; then
            grep -Fq 'FFT direct solve DONE' rank_0.log
            grep -Eq "RAR_LCDM_RESTORED_DM_V1 +$cdm *$" rank_0.log
        else
            grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
        fi
        py zoom_resume.py compare "$model" "$parent" output_00001/data_00001.h5 --reader-ranks "$ranks" >overlap.json
        next=output_00002/data_00002.h5
        py zoom_epoch.py measure "$model" "$next" --cap 20 --fixed-epoch --target "$aim" >summary.json
        py g451_l13_restart.py audit "$model" "$parent" "$next" policy.json >population.json
        sha256sum --strict --status -c inputs.sha256
        sha256sum "${logs[@]}" >logs.sha256
        sha256sum output_00002/{COMPLETE,info_00002.txt,header_00002.txt,data_00002.h5} >checkpoint.sha256
        sha256sum job.sbatch revision.txt policy.json inputs.sha256 overlap.json summary.json \
            population.json logs.sha256 checkpoint.sha256 >artifacts.sha256
        echo "G451_L13_Z71_VERIFIED $model" >COMPLETE
        ;;
    *) exit 2 ;;
esac
