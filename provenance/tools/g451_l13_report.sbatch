#!/bin/bash
#SBATCH --job-name=rar-g451-l13-report
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_report_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 mode=$2 id=${SLURM_JOB_ID:?}
[[ $rev =~ ^[a-f0-9]{40}$ && $id =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_l13_report.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_l13_report_${mode}_$id
case $mode in
    register)
        [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[1-9][0-9]*$ && $3 != "$4" ]]
        ;;
    replay)
        [[ $# == 2 ]]
        left=1801900 right=1801899 prefix=g451_epoch marker=G451_EPOCH_VERIFIED
        ;;
    first)
        [[ $# == 5 ]]
        for job in "$3" "$4" "$5"; do [[ $job =~ ^[1-9][0-9]*$ && $job != "$id" ]]; done
        staged=$base/initial_conditions/g451_reader_inputs_$3 left=$4 right=$5
        [[ $left != "$right" && $3 != "$left" && $3 != "$right" ]]
        prefix=g451_l13_epoch marker=G451_L13_EPOCH_VERIFIED
        ;;
    *) exit 2 ;;
esac
mkdir "$out"; cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
if [[ $mode == register ]]; then
    controller=$base/analysis/g451_l13_continue_$3
    (cd "$controller"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$controller"/{COMPLETE,artifacts.sha256} >parents.sha256
    if grep -Fxq G451_L13_EPOCHS_RESOURCE_REVIEW "$controller/COMPLETE"; then
        cp "$controller/plan.json" .
        sha256sum job.sbatch revision.txt parents.sha256 plan.json >artifacts.sha256
        echo G451_L13_REPORT_AWAITS_OUTPUTS >COMPLETE
        exit 0
    fi
    grep -Fxq G451_L13_EPOCHS_SUBMITTED "$controller/COMPLETE"
    "$py" -sB - "$controller/children.jsonl" "$4" >jobs.txt <<'PYCODE'
import json
from pathlib import Path
import re
import sys

rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
jobs = {row["model"]: row["job"] for row in rows}
assert len(rows) == 2 and set(jobs) == {"l", "q"} and jobs["l"] != jobs["q"]
for row in rows:
    assert re.fullmatch(r"[1-9][0-9]*", row["job"])
    assert row["command"][-6:-2] == [row["model"], "g451", sys.argv[2], "l13_epoch"]
print(jobs["l"], jobs["q"])
PYCODE
    read -r left right <jobs.txt
    name=rar-g451-l13-first-report
    queued=$(squeue -h -u "$USER" -n "$name" -o '%i')
    [[ -z $queued ]]
    job=$(sbatch --parsable --no-requeue --kill-on-invalid-dep=yes --job-name="$name" \
          --partition=normal,normal1,normal2 --ntasks=1 --cpus-per-task=2 --mem=12G --time=00:30:00 \
          --dependency="afterok:$id:$left:$right" "$out/job.sbatch" "$rev" first "$4" "$left" "$right")
    job=${job%%;*}
    [[ $job =~ ^[1-9][0-9]*$ ]]
    scontrol write batch_script "$job" report.spooled.sbatch >/dev/null
    cmp job.sbatch report.spooled.sbatch
    printf '%s\n' "$job" >report_job.txt
    sha256sum job.sbatch revision.txt parents.sha256 jobs.txt report_job.txt >artifacts.sha256
    echo G451_L13_REPORT_SUBMITTED >COMPLETE
    exit 0
fi
printf '%s\n' 'Read-only analysis of two verified checkpoints. RAMSES outputs and backups requested: 0.' >output_policy.txt
: >parents.sha256
if [[ $mode == first ]]; then
    (cd "$staged"; grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$staged"/{COMPLETE,artifacts.sha256} >>parents.sha256
fi
paths=()
for spec in l:"$left" q:"$right"; do
    IFS=: read -r model job <<<"$spec"
    run=$base/runs/${prefix}_${model}_$job
    data=output_00001/data_00001.h5
    (cd "$run"; test ! -e FAILED && test -f "$data" && test ! -L "$data"
     grep -Fxq "$marker $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     awk '$2 == "rank_0.log"' logs.sha256 | sha256sum --strict --status -c -
     if [[ $mode == first ]]; then
         grep -Fxq "$(sha256sum "$staged/artifacts.sha256")" inputs.sha256
     fi)
    sha256sum "$run"/{COMPLETE,artifacts.sha256,checkpoint.sha256,summary.json} >>parents.sha256
    paths+=("$run/$data")
done
history=g451_region_history_1860287
show "results/$history/artifacts.sha256" >selection.sha256
for name in origins.csv.gz membership.csv history.csv; do
    cp "$base/analysis/$history/$name" .
    awk -v file="$name" '$2 == file' selection.sha256 | sha256sum --strict --status -c -
done
for name in g451_l13_report g451_budget g451_resources zoom_checkpoint_outlook \
    g451_centre_rings g451_gas_report g451_rotation_extent g451_region_history \
    zoom_paired_ages zoom_tag_spin zoom_inner_spin lcdm_g434_trace_density \
    g451_rar_epoch g451_rar zoom_stellar_groups rar_zoom_matched_rar \
    rar_zoom_force_convergence rar_zoom_ring_forces rar_zoom_gas_rotation \
    ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
sacct -P -X -j "$left,$right" -o JobIDRaw,JobID,State,ExitCode,AllocCPUS,ElapsedRaw >accounting.psv
printf '%s\n' "${paths[@]}" >snapshots.txt
"$py" -sB g451_l13_report.py "$mode" "${paths[@]}" "$left" "$right" >report.json
extra=()
if [[ $mode == replay ]]; then
    archive=g451_centre_rings_1860326
    show "results/$archive/centre_rings.json" >reference.json
    show "results/$archive/artifacts.sha256" |
        awk '$2 == "centre_rings.json" {print $1 "  reference.json"}' |
        sha256sum --strict --status -c -
    "$py" -sB - >replay.txt <<'PY'
import json
import numpy as np

with open("reference.json") as handle:
    reference = json.load(handle)["epoch"]
with open("report.json") as handle:
    report = json.load(handle)
for model, branch in report["models"].items():
    gas = branch["gas_streaming"]
    expected = reference[model]
    assert gas["status"] == "measured"
    assert gas["selections"] == expected["selections"]
    assert gas["profiles"].keys() == expected["profiles"].keys()
    for name, row in gas["profiles"].items():
        old = expected["profiles"][name]
        np.testing.assert_array_equal(row["xyz_box"], old["xyz_box"])
        fields = ("r_kpc", "vphi_kms", "vr_rms_kms", "sigma_phi_kms", "max_cell_kpc")
        for field in fields:
            np.testing.assert_allclose([ring[field] for ring in row["rings"]],
                                       [ring[field] for ring in old["rings"]], rtol=1e-11, atol=1e-14)
    assert branch["region"]["active_stars"] == branch["stellar_aperture"]["positive_mass_stars"] == 0
    assert {target for target in branch["forecast"]} == {"z49_reference", "z39"}
    assert all(target["longest_hours"] > 0 for target in branch["forecast"].values())
print("Reproduced archived G451 ring velocities, sampling, and the pre-stellar census of both arms.")
PY
    extra=(reference.json replay.txt)
fi
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt output_policy.txt parents.sha256 selection.sha256 accounting.psv \
    snapshots.txt *.py origins.csv.gz membership.csv history.csv report.json "${extra[@]}" >artifacts.sha256
echo "G451_L13_REPORT_VERIFIED $mode" >COMPLETE
