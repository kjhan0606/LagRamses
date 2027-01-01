#!/bin/bash
#SBATCH --job-name=rar-g451-epoch-chain
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_epoch_chain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_epoch_chain_%j.err
# One allocation per matched epoch. No RAMSES integration runs inside this job.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 stage=$2 id=${SLURM_JOB_ID:?}
[[ $rev =~ ^[a-f0-9]{40}$ && $id =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
case "$stage" in
    z29) [[ $# == 6 ]] ;;
    z24|z19|z14|z9|z7|z4|z3|z2|z1|z0) [[ $# == 9 ]] ;;
    *) exit 2 ;;
esac
[[ $4 =~ ^[0-9a-f]{40}$ ]]
for job in "$3" "$5" "$6"; do [[ $job =~ ^[1-9][0-9]*$ ]]; done
[[ $(printf '%s\n' "$id" "$3" "$5" "$6" | sort -u | wc -l) == 4 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_epoch_chain.sbatch)
root=$base/analysis/g451_epoch_chain_$id
mkdir "$root"
cd "$root"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s %s %s %s %s\n' "$rev" "$stage" "$id" "$5" "$6" >binding.txt
mkdir scripts
for name in g451_pair_update g451_rar_epoch g451_resolution g451_forward; do
    show "$name.sbatch" >"scripts/$name.sbatch"
done
sha256sum job.sbatch revision.txt binding.txt scripts/*.sbatch >inputs.sha256
printf 'phase|exit_code\n' >steps.psv
record(){
    local path=$base/analysis/g451_${1}_$id
    test ! -e "$path/FAILED"
    grep -Fxq "$rev" "$path/revision.txt"
    cmp "$path/job.sbatch" "scripts/g451_$1.sbatch"
    (cd "$path"; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$path"/{COMPLETE,artifacts.sha256} >>results.sha256
}

# The first phase checks both writers. Its failure must prevent the next restart.
export G451_PAIR_WORKERS=2
timeout -k 60 30m /bin/bash "$root/scripts/g451_pair_update.sbatch" "$@" >pair.log 2>&1
unset G451_PAIR_WORKERS
grep -Fxq "G451_PAIR_VERIFIED $stage" "$base/analysis/g451_pair_update_$id/COMPLETE"
record pair_update
echo 'pair_update|0' >>steps.psv

# Preserve the previous afterany policy for optional measurements. Each job
# sees the same verified pair and keeps its own directory and provenance.
diagnostic(){
    local name=$1 limit=$2 marker=$3 status=0
    shift 3
    timeout -k 60 "$limit" /bin/bash "$root/scripts/g451_$name.sbatch" "$rev" "$@" >"$name.log" 2>&1 || status=$?
    printf '%s|%s\n' "$name" "$status" >>steps.psv
    if (( status == 0 )); then
        grep -Fxq "$marker $stage" "$base/analysis/g451_${name}_$id/COMPLETE"
        record "$name"
    else
        test ! -e "$base/analysis/g451_${name}_$id/COMPLETE"
        printf 'Measurement %s failed with status %s\n' "$name" "$status" >&2
    fi
}
diagnostic rar_epoch 40m G451_RAR_EPOCH_VERIFIED "$id" "$rev"
diagnostic resolution 20m G451_RESOLUTION_VERIFIED "$stage" "$id" "$6" "$rev" "$id"
sha256sum --strict --status -c inputs.sha256 results.sha256
args=("$rev" "${stage#z}" "$5" "$6" "$id" "$rev")
case "$stage" in z29|z24) ;; *) args+=("$id" "$id") ;; esac
/bin/bash "$root/scripts/g451_forward.sbatch" "${args[@]}" >forward.log 2>&1
marker=$base/analysis/g451_forward_$id/COMPLETE
if [[ $stage == z0 ]]; then
    grep -Fxq 'G451_FORWARD_PRESENT_REVIEW' "$marker"
else
    grep -Exq 'G451_FORWARD_(SUBMITTED|ROTATION_REVIEW)' "$marker"
fi
record forward
echo 'forward|0' >>steps.psv
sha256sum --strict --status -c inputs.sha256 results.sha256
sha256sum job.sbatch revision.txt binding.txt inputs.sha256 results.sha256 steps.psv ./*.log >artifacts.sha256
echo "G451_EPOCH_CHAIN_VERIFIED $stage" >COMPLETE
