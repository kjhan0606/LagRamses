#!/bin/bash
#SBATCH --job-name=rar-g451-llf-outlook
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf_outlook_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf_outlook_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
source_id=$2
[[ $# -ge 2 && $rev =~ ^[a-f0-9]{40}$ && $source_id =~ ^[1-9][0-9]*$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_llf_outlook.sbatch)
if [[ ${3:-} == rehearse && -z ${SLURM_JOB_ID:-} ]]; then
    out=$(mktemp -d /tmp/g451_llf_outlook_XXXXXXXX)
    echo "$out"
else
    [[ $# == 2 && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
    out=$base/analysis/g451_llf_outlook_$SLURM_JOB_ID
    mkdir "$out"
fi
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
mkdir tools results
for module in g451_llf_outlook g451_time_outlook g451_budget g451_resources g451_l13_history \
    zoom_checkpoint_outlook test_g451_time_outlook test_g451_llf_outlook; do
    show "tools/$module.py" >"tools/$module.py"
done
inputs=(g451_z71_rehearsal_1919917/l12.psv g451_z49_rehearsal_1919917/{later.psv,revised.json}
        g451_first_common_expansion_20270101/archived_l12_headers.json g451_l13_report_replay_1914634/report.json
        g451_l13_first_pair_1915476_1915477/plan.json g451_llf32_restart_1913181/comparison.json
        g451_recovery_overlap_1910320/comparison.json g451_z39_q_diagnosis_1913386/{q_z29_budget.json,q_parent_accounting.psv})
for input in "${inputs[@]}"; do
    mkdir -p "results/${input%/*}"
    show "results/$input" >"results/$input"
done
(cd tools; "$py" -sB -m unittest -v test_g451_time_outlook test_g451_llf_outlook) >tests.txt 2>&1
"$py" -sB tools/g451_llf_outlook.py --pilot >pilot.json
if [[ ${3:-} == rehearse ]]; then exit 0; fi
status=$base/analysis/g451_l13_common_status_$source_id
grep -Fxq G451_L13_COMMON_STATUS_PUBLISHED "$status/COMPLETE"
test ! -e "$status/FAILED"
product=$status/l13-common-status.json
sha256sum "$product" "$status/artifacts.sha256" >parents.sha256
grep -Fxq "$(cd "$status"; sha256sum l13-common-status.json)" "$status/artifacts.sha256"
extras=()
verified=$("$py" -IsB -c 'import json,sys; print(json.load(open(sys.argv[1]))["verified"])' "$product")
[[ $verified == True || $verified == False ]]
if [[ $verified == True ]]; then
    opts=()
    run=$base/runs/g451_z39_l_1913267
    if [[ -f $run/COMPLETE && ! -e $run/FAILED ]]; then
        sacct -XnP -j 1913267 --format=JobIDRaw,State,ExitCode,ElapsedRaw,AllocCPUS >llf.row
        extras+=(llf.row)
        if grep -Eq '^1913267\|COMPLETED\|0:0\|[1-9][0-9]*\|32$' llf.row; then
            { echo 'JobIDRaw|State|ExitCode|ElapsedRaw|AllocCPUS'; cat llf.row; } >accounting.psv
            sha256sum "$run"/{COMPLETE,artifacts.sha256,policy.json,summary.json} >>parents.sha256
            extras+=(accounting.psv)
            opts=(--completed-lcdm "$run" accounting.psv)
        fi
    fi
    "$py" -sB tools/g451_llf_outlook.py --status "$product" "${opts[@]}" >outlook.json
    grep -Fq '"basis": "measured_first_allocations"' outlook.json
    marker=G451_LLF_OUTLOOK_MEASURED_FIRST_PAIR
else
    echo '{"status":"unverified_first_pair","status_job":"'"$source_id"'"}' >outlook.json
    marker=G451_LLF_OUTLOOK_NO_MEASUREMENT
fi
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt tools/*.py results/*/* tests.txt pilot.json parents.sha256 outlook.json "${extras[@]}" >artifacts.sha256
echo "$marker" >COMPLETE
