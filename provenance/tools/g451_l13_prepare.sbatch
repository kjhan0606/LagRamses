#!/bin/bash
#SBATCH --job-name=rar-g451-l13-prepare
#SBATCH --partition=normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=44G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_prepare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_prepare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 5 && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
id=$SLURM_JOB_ID
rev=$1
ic_job=$2
ic_rev=$3
cutoff_rev=$4
reader_rev=$5
for revision in "$rev" "$ic_rev" "$cutoff_rev" "$reader_rev"; do
    [[ $revision =~ ^[a-f0-9]{40}$ ]]
done
[[ $id =~ ^[1-9][0-9]*$ && $ic_job =~ ^[1-9][0-9]*$ && $id != "$ic_job" ]]
show() { git -C "$repo" show "$1:provenance/tools/$2"; }
cmp "$0" <(show "$rev" g451_l13_prepare.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

seed=$base/initial_conditions/g451_l13_ic_pair_$ic_job
grep -Fxq G451_L13_IC_PAIR_VERIFIED "$seed/COMPLETE"
grep -Fxq "$ic_rev" "$seed/revision.txt"
free=$(df -B1 --output=avail "$base" | tail -1)
profile=$(stat -Lc %s "$seed"/l/ics/level_*/ic_refmap | awk '{n+=$1}END{printf "%.0f",n}')
# The reader prepares seven fields and the cutoff can write two masks.
(( free > 9*profile+8*1024**3 ))

cutoff=$base/analysis/g451_grafic_cutoff_$id
reader=$base/initial_conditions/g451_reader_inputs_$id
[[ ! -e $cutoff && ! -e $reader ]]
out=$base/analysis/g451_l13_prepare_$id
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf 'Paired initial-condition preparation. No integration, snapshots or backups. Free bytes %s. Reader output %s. Cutoff output %s.\n' \
    "$free" "$reader" "$cutoff" >policy.txt
show "$cutoff_rev" g451_grafic_cutoff.sbatch >cutoff.sbatch
show "$reader_rev" g451_reader_inputs.sbatch >reader.sbatch
printf 'role|revision|directory\ncutoff|%s|%s\nreader|%s|%s\n' \
    "$cutoff_rev" "$cutoff" "$reader_rev" "$reader" >workers.psv

/bin/bash "$out/cutoff.sbatch" "$cutoff_rev" g451 "$ic_job" "$ic_rev" >cutoff.log 2>&1 &
cutoff_pid=$!
/bin/bash "$out/reader.sbatch" "$reader_rev" g451 "$ic_job" native 13 >reader.log 2>&1 &
reader_pid=$!
cutoff_status=0
reader_status=0
wait "$cutoff_pid" || cutoff_status=$?
wait "$reader_pid" || reader_status=$?
printf 'worker|exit_code\ncutoff|%d\nreader|%d\n' "$cutoff_status" "$reader_status" >exit.psv
(( cutoff_status == 0 && reader_status == 0 ))

for worker in "$cutoff" "$reader"; do
    (cd "$worker"; [[ ! -e FAILED ]]; sha256sum --strict --status -c artifacts.sha256)
done
grep -Fxq 'GRAFIC_L12_CUTOFF_VERIFIED g451' "$cutoff/COMPLETE"
grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED "$reader/COMPLETE"
sha256sum job.sbatch revision.txt policy.txt workers.psv exit.psv cutoff.sbatch reader.sbatch \
    cutoff.log reader.log "$cutoff"/{artifacts.sha256,COMPLETE} "$reader"/{artifacts.sha256,COMPLETE} \
    >artifacts.sha256
printf '%s\n' G451_L13_PREPARATION_VERIFIED >COMPLETE
