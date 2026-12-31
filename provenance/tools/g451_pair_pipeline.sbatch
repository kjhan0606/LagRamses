#!/bin/bash
#SBATCH --job-name=rar-g451-pair-pipeline
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_pipeline_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_pair_pipeline_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
id=${SLURM_JOB_ID:?}
[[ $rev =~ ^[a-f0-9]{40}$ && $id =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_pair_pipeline.sbatch)
case $stage in
    step621)
        [[ $# == 2 ]]
        mass=(g451)
        pair=(step621)
        forward=()
        ;;
    z39)
        [[ $# == 7 && $6 =~ ^[a-f0-9]{40}$ ]]
        for n in "$3" "$4" "$5" "$7"; do [[ $n =~ ^[1-9][0-9]*$ ]]; done
        [[ $(printf '%s\n' "$id" "$3" "$4" "$5" "$7" | sort -u | wc -l) == 5 ]]
        mass=(g451_z39 "$4" "$3")
        pair=(z39 "$5" "$6" "$4" "$3")
        forward=(39 "$3" "$4" "$id" "$rev" "$id" "$7")
        ;;
    *) exit 2 ;;
esac
root=$base/analysis/g451_pair_pipeline_$id
mkdir "$root"
cd "$root"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
mkdir scripts
for name in zoom_mass_history g451_pair_update g451_rotation_extent g451_forward; do
    show "$name.sbatch" >"scripts/$name.sbatch"
done

run(){ /bin/bash "$root/scripts/$1.sbatch" "$rev" "${@:2}"; }
finish(){
    local name=$1 pid=$2 status=0
    wait "$pid" || status=$?
    printf '%s|%s\n' "$name" "$status" >>workers.psv
    return "$status"
}
printf 'worker|exit_code\n' >workers.psv
run zoom_mass_history "${mass[@]}" >mass.log 2>&1 &
mass_pid=$!
run g451_pair_update "${pair[@]}" >kinematics.log 2>&1 &
pair_pid=$!
status=0
finish mass "$mass_pid" || status=$?
finish kinematics "$pair_pid" || status=$?
(( status == 0 ))

analysis=()
for name in zoom_mass_history g451_pair_update; do
    result=$base/analysis/${name}_$id
    analysis+=("$result/COMPLETE" "$result/artifacts.sha256")
done
run g451_rotation_extent "$id" "$rev" "$stage" >rotation.log 2>&1 &
rotation_pid=$!
if (( ${#forward[@]} )); then
    run g451_forward "${forward[@]}" >forward.log 2>&1 &
    forward_pid=$!
fi
rotation_status=0
finish rotation "$rotation_pid" || rotation_status=$?
if (( rotation_status == 0 )); then
    result=$base/analysis/g451_rotation_extent_$id
    analysis+=("$result/COMPLETE" "$result/artifacts.sha256")
fi
if (( ${#forward[@]} )); then
    finish forward "$forward_pid"
    result=$base/analysis/g451_forward_$id
    grep -Fxq G451_FORWARD_SUBMITTED "$result/COMPLETE"
    analysis+=("$result/COMPLETE" "$result/artifacts.sha256")
else
    (( rotation_status == 0 ))
fi
sha256sum job.sbatch revision.txt workers.psv scripts/*.sbatch ./*.log "${analysis[@]}" >artifacts.sha256
printf 'G451_PAIR_PIPELINE_VERIFIED %s\n' "$stage" >COMPLETE
