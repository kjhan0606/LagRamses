#!/bin/bash
#SBATCH --job-name=rar-g451-l13-continue
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_continue_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_continue_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
l=$3
q=$4
early=${5:-}
[[ ( $# == 4 || $# == 5 ) && $rev =~ ^[a-f0-9]{40}$ && "$stage:$l:$q" =~ ^[1-9][0-9]*:[1-9][0-9]*:(0|[1-9][0-9]*)$ ]]
[[ $stage != "$l" && $stage != "$q" && $l != "$q" ]]
if [[ $# == 5 ]]; then
    [[ $q != 0 && $early =~ ^[1-9][0-9]*$ && $early != "$l" && $early != "$q" && $early != "$stage" ]]
fi
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show() { git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l13_continue.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
root=$base/initial_conditions/g451_reader_inputs_$stage
grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED "$root/COMPLETE"
(cd "$root"; sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_l13_continue_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
verify_model() {
    local model=$1 current=$2 initial=$3 epoch=$4
    local first=$base/runs/g451_first_${model}_$current
    local old=$base/runs/g451_first_${model}_$initial
    local reference=$base/runs/g451_epoch_${model}_$epoch
    (cd "$first"
     test ! -e FAILED
     grep -Fxq "G451_INITIAL_STEP_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256
     grep -Fxq "$(sha256sum "$root/artifacts.sha256")" inputs.sha256
     cmp capacity.json "$root/capacity.json"
     cmp effective.nml "$root/$model/effective.nml")
    (cd "$old"
     grep -Fxq "G451_INITIAL_STEP_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    (cd "$reference"
     grep -Fxq "G451_EPOCH_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$first/artifacts.sha256" "$old/artifacts.sha256" "$reference/artifacts.sha256"
}
verify_model l "$l" 1801736 1801900 >lcdm_parents.sha256 2>lcdm_verify.log &
lcdm_pid=$!
pids=("$lcdm_pid")
parent_lists=(lcdm_parents.sha256)
verification=(lcdm_parents.sha256 lcdm_verify.log)
ids=$l,1801736,1801900
if [[ $q != 0 ]]; then
    verify_model q "$q" 1801737 1801899 >qumond_parents.sha256 2>qumond_verify.log &
    pids+=("$!")
    parent_lists+=(qumond_parents.sha256)
    verification+=(qumond_parents.sha256 qumond_verify.log)
    ids+=,$q,1801737,1801899
fi
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=$?; done
(( status == 0 ))

census=$base/analysis/zoom_first_mass_1801836
(cd "$census"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
sha256sum "$root"/{artifacts.sha256,COMPLETE} "$census/artifacts.sha256" >parents.sha256
cat "${parent_lists[@]}" >>parents.sha256
if [[ -n $early ]]; then
    launch=$base/analysis/g451_l13_continue_$early
    sacct -nPX -j "$early" -o JobIDRaw,State%40,ExitCode >early_accounting.psv
    read -r reported state exit_code < <(tr '|' ' ' <early_accounting.psv)
    [[ $(wc -l <early_accounting.psv) == 1 && $reported == "$early" ]]
    verification+=(early_accounting.psv)
    case "$state" in
        COMPLETED)
            [[ $exit_code == 0:0 ]]
            (cd "$launch"; test ! -e FAILED
             grep -Exq 'G451_L13_LCDM_EPOCH_(SUBMITTED|RESOURCE_REVIEW)' COMPLETE
             grep -Fxq "$rev" revision.txt
             sha256sum --strict --status -c artifacts.sha256)
            sha256sum "$launch"/{COMPLETE,artifacts.sha256} >>parents.sha256
            ;;
        FAILED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|PREEMPTED|CANCELLED) early= ;;
        *) echo "Early LCDM registration has not terminated: $state" >&2; exit 1 ;;
    esac
fi
for file in g451_l13_continue.py g451_resources.py zoom_epoch.py peak_qpp_p3_epoch.py g451_first_step.sbatch; do
    show "$file" >"$file"
done
sacct -P --units=K -j "$ids" -o \
    JobID,AllocCPUS,NTasks,MaxRSS,State,ExitCode,ElapsedRaw >accounting.psv
sha256sum job.sbatch revision.txt ./*.py g451_first_step.sbatch accounting.psv parents.sha256 \
    "${verification[@]}" >inputs.sha256
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_l13_continue.py "$rev" "$stage" "$l" "$q" ${early:+"$early"}
sha256sum --strict --status -c inputs.sha256 parents.sha256
files=(plan.json)
if test -s reused_lcdm.psv; then files+=(reused_lcdm.psv); fi
prefix=G451_L13_EPOCHS
if [[ $q == 0 ]]; then prefix=G451_L13_LCDM_EPOCH; fi
if test -s children.jsonl; then
    files+=(children.jsonl)
    if [[ ! -s reused_lcdm.psv ]]; then files+=(scheduler_l.txt); fi
    if [[ $q != 0 ]]; then files+=(scheduler_q.txt); fi
fi
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 "${files[@]}" >artifacts.sha256
if test -s children.jsonl; then
    echo "${prefix}_SUBMITTED" >COMPLETE
else
    echo "${prefix}_RESOURCE_REVIEW" >COMPLETE
fi
