#!/bin/bash
#SBATCH --job-name=rar-g451-register-rotation29
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_register_rotation29_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_register_rotation29_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
owner=1914530
pin=8764a176dc621ac37f10b2e28d8b329feb454d72
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$1:provenance/tools/$2"; }
cmp "$0" <(show "$rev" g451_z29_rotation.sbatch)
src=$base/analysis/g451_forward_$owner
(cd "$src"
 test ! -e FAILED
 grep -Fxq G451_FORWARD_SUBMITTED COMPLETE
 grep -Fxq "$pin" revision.txt
 cmp job.sbatch <(show "$pin" g451_forward.sbatch)
 sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_register_rotation29_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show "$rev" g451_z29_rotation.py >select_pair.py
show "$rev" g451_rotation_extent.sbatch >measure.sbatch
sha256sum "$src"/{COMPLETE,artifacts.sha256,plan.json,jobs.json,children.jsonl} >parents.sha256
pair=$(/home/kjhan/miniconda3/bin/python -IsB select_pair.py "$src" "$owner" "$pin")
[[ $pair =~ ^[1-9][0-9]*$ ]]
echo "$pair" >pair.txt
name=rar-g451-z29-proper-rotation
squeue -u "$USER" -h -n "$name" -o '%i|%j' >queue.psv
test ! -s queue.psv
sha256sum --strict --status -c parents.sha256
# Reserve one read-only comparison per paired output, even on a second registration.
claim=$base/analysis/g451_rotation_z29_pair_$pair
mkdir "$claim"
echo "$SLURM_JOB_ID" >"$claim/registrar.txt"
for key in $(compgen -e);do
    case "$key" in SLURM_*|SLURMD_*|SBATCH_*) unset "$key";;esac
done
job=$(sbatch --parsable --no-requeue --kill-on-invalid-dep=yes --job-name="$name" \
    --partition=debug,normal,normal1,normal2 --dependency=afterok:"$pair" \
    "$out/measure.sbatch" "$rev" "$pair" "$pin" z29)
[[ $job =~ ^[1-9][0-9]*$ ]]
echo "$job" >"$claim/job.txt"
echo "$job" >job.txt
scontrol write batch_script "$job" - | cmp - measure.sbatch
sha256sum job.sbatch revision.txt select_pair.py measure.sbatch parents.sha256 pair.txt job.txt >artifacts.sha256
echo G451_ROTATION_Z29_REGISTERED >COMPLETE
