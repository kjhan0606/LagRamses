#!/bin/bash
#SBATCH --job-name=rar-g451-ic-resolution
#SBATCH --partition=normal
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
[[ $rev =~ ^[0-9a-f]{40}$ && $mode =~ ^(register|compare|replay)$ ]]
for job in "${@:3}"; do [[ $job =~ ^[1-9][0-9]*$ ]]; done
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
    py - "$parent/children.jsonl" "$4" "$5" "$6" "$id" >prerequisites.txt <<'PY'
import json
import os
from pathlib import Path
import re
import subprocess
import sys

path, stage, low_l, low_q, registrar = sys.argv[1:]
rows = [json.loads(row) for row in Path(path).read_text().splitlines()]
jobs = {row["model"]: row["job"] for row in rows}
assert len(rows) == 2 and set(jobs) == {"l", "q"}
for row in rows:
    assert re.fullmatch(r"[1-9][0-9]*", row["job"])
    assert row["command"][-6:-2] == [row["model"], "g451", stage, "l13_epoch"]
prerequisites = [low_l, low_q, jobs["l"], jobs["q"]]
assert len(set([registrar, stage, *prerequisites])) == 6
accounting = subprocess.check_output(
    ["sacct", "-XnP", "-j", ",".join(prerequisites), "-o", "JobID,State,ExitCode"], text=True)
recorded = {job: (state, status) for job, state, status in
            (row.split("|") for row in accounting.splitlines())}
live = set(subprocess.check_output(
    ["squeue", "-h", "-u", os.environ["USER"], "-o", "%i"], text=True).splitlines())
waiting = [registrar]
for job in prerequisites:
    if recorded.get(job) == ("COMPLETED", "0:0"):
        continue
    if job not in live:
        raise ValueError(f"Prerequisite {job} has no successful or live Slurm record")
    waiting.append(job)
print(jobs["l"], jobs["q"], ":".join(waiting))
PY
    read -r high_l high_q dependencies <prerequisites.txt
    options=(--kill-on-invalid-dep=yes --dependency="afterok:$dependencies"
             --job-name=rar-g451-ic-resolution-compare --partition=normal1 --ntasks=1
             --cpus-per-task=2 --mem=12G --time=00:30:00
             "$out/job.sbatch" "$rev" compare "$4" "$5" "$6" "$high_l" "$high_q")
    sbatch --test-only "${options[@]}" >scheduler_check.txt 2>&1
    # Keep a single submission receipt for this set of L13 children.
    claim=$base/analysis/g451_ic_resolution_from_$3
    mkdir "$claim"
    echo "$id" >"$claim/registrar"
    child=$(sbatch --parsable "${options[@]}" 2>submission.err)
    child=${child%%;*}
    [[ $child =~ ^[1-9][0-9]*$ ]]
    printf '%s\n' "$child" >"$claim/analysis_job"
    printf '%s\n' "$child" >analysis_job.txt
    sha256sum job.sbatch revision.txt parents.sha256 prerequisites.txt \
        scheduler_check.txt analysis_job.txt >artifacts.sha256
    echo G451_IC_RESOLUTION_SUBMITTED >COMPLETE
    exit 0
fi

[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
if [[ $mode == compare ]]; then
    [[ $# == 7 && $(printf '%s\n' "${@:3}" | sort -u | wc -l) == 5 ]]
    staged=$base/initial_conditions/g451_reader_inputs_$3
    (cd "$staged"; grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    runs=("$base/runs/g451_l12_epoch_l_$4" "$base/runs/g451_l13_epoch_l_$6"
          "$base/runs/g451_l12_epoch_q_$5" "$base/runs/g451_l13_epoch_q_$7")
    for high in "${runs[1]}" "${runs[3]}"; do
        grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" "$high/inputs.sha256"
    done
    sha256sum "$staged"/{COMPLETE,artifacts.sha256} >initial_inputs.sha256
else
    [[ $# == 2 ]]
    staged=unused
    left=$base/runs/g451_epoch_l_1801900
    right=$base/runs/g451_epoch_q_1801899
    runs=("$left" "$left" "$right" "$right")
    sha256sum "$left"/{COMPLETE,checkpoint.sha256} \
        "$right"/{COMPLETE,checkpoint.sha256} >initial_inputs.sha256
fi
for name in g451_ic_resolution g451_region_history g451_radial_flow zoom_inner_spin zoom_paired_ages \
    lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
catalogue=results/g451_region_history_1860287
show "$catalogue/parent_cells.csv.gz" >parent_cells.csv.gz
show "$catalogue/artifacts.sha256" | awk '$2=="parent_cells.csv.gz"' | sha256sum --strict --status -c -
printf '%s\n' "${runs[@]}" >runs.txt
printf '%s\n' "Read-only checkpoint comparison. Zero simulation outputs or backups."
py g451_ic_resolution.py "$mode" "$staged" "${runs[@]}"
sha256sum job.sbatch revision.txt initial_inputs.sha256 runs.txt ./*.py \
    parent_cells.csv.gz comparison.json >artifacts.sha256
printf 'G451_IC_RESOLUTION_VERIFIED %s\n' "$mode" >COMPLETE
