#!/bin/bash
#SBATCH --job-name=rar-g451-l13-capacity
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_capacity_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 stage=$2 failed=$3 id=${SLURM_JOB_ID:?}
[[ $# == 3 && $rev =~ ^[a-f0-9]{40}$ && "$stage:$failed:$id" =~ ^[1-9][0-9]*:[1-9][0-9]*:[1-9][0-9]*$ ]]
[[ $stage != "$failed" && $id != "$stage" && $id != "$failed" ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_l13_capacity.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/initial_conditions/g451_reader_inputs_$stage
failure=$base/runs/g451_first_l_$failed
out=$base/initial_conditions/g451_reader_inputs_$id
(cd "$old"; grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp lcdm.nml l/effective.nml; cmp qumond.nml q/effective.nml)
(cd "$failure"; test -s FAILED; test ! -e COMPLETE
 cmp "$old/lcdm.nml" effective.nml; cmp "$old/capacity.json" capacity.json
 grep -Fxq "$(sha256sum "$old/artifacts.sha256")" inputs.sha256
 shopt -s nullglob
 outputs=(output_* backup_*); logs=(rank_*.log)
 test "${#outputs[@]}" = 0; test "${#logs[@]}" = 32)
sacct -XnP -j "$failed" -o JobIDRaw,State | grep -Fxq "$failed|FAILED"
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$old"/{COMPLETE,artifacts.sha256,capacity.json,views.sha256} \
    "$failure"/{FAILED,capacity.json,effective.nml,inputs.sha256} "$failure"/rank_*.log >parents.sha256
for name in g451_l13_capacity test_g451_l13_capacity g451_l13_continue g451_first_audit \
    g451_resources zoom_epoch peak_qpp_p3_epoch lcdm_g434_trace_density; do
    show "tools/$name.py" >"$name.py"
done
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do
    git -C "$repo" show "$rev:tests/$name.py" >"$name.py"
done
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_l13_capacity >test.log 2>&1 || { cat test.log >&2; exit 1; }
"$py" -sB g451_l13_capacity.py "$old" "$failure" "$stage" "$failed"
cp "$old/views.sha256" .
sha256sum --strict --status -c views.sha256 parents.sha256
cmp lcdm.nml l/effective.nml; cmp qumond.nml q/effective.nml
printf '%s\n' 'Reuse verified G451 L13 GRAFIC files. Update fixed memory capacities. Zero simulation dumps or backups.' >policy.txt
sha256sum job.sbatch revision.txt parents.sha256 *.py test.log >inputs.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 policy.txt views.sha256 memory.json \
    capacity.json lcdm.nml qumond.nml l/effective.nml q/effective.nml >artifacts.sha256
echo G451_PAIRED_READER_INPUTS_VERIFIED >COMPLETE
