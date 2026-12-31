#!/bin/bash
#SBATCH --job-name=rar-g451-parent-assembly
#SBATCH --partition=normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_assembly_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_assembly_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_parent_assembly.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ /home/kjhan/miniconda3/bin/python -sB "$@"; }

out=$base/analysis/g451_parent_assembly_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
scratch=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/g451-parent.${SLURM_JOB_ID}.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
(( $(df -B1 --output=avail "$scratch" | tail -1) > 3*1024**3 ))
cp "$0" job.sbatch
echo "$rev" >revision.txt
parent=$base/runs/lcdm_z0_parent_direct_1271100
hop=$base/analysis/hop_lcdm_z0_1271118
test -f "$parent/COMPLETE" && test -f "$hop/COMPLETE"
for program in g451_parent_assembly lcdm_z0_center_sensitivity ramses_snapshot_units zoom_paired_ages; do
    show "tools/$program.py" >"$program.py"
done
stage(){
    local archive=$1 file=$2 manifest=$3 dest=$4
    show "results/$archive/$file" >"$dest"
    show "results/$archive/$manifest" | awk -v file="$file" -v dest="$dest" \
        '$2==file {print $1 "  " dest}' | sha256sum --strict --status -c -
}
stage zoom_inner_origins_1804608 membership.csv artifacts.sha256 inner_membership.csv
stage zoom_inner_origins_1804608 parent.sha256 artifacts.sha256 parent.sha256
stage lcdm_photometric_zoom_1578501 center_sensitivity.json results.sha256 centres.json
stage lcdm_photometric_zoom_1578501 candidate_traces.npz results.sha256 traces.npz
(cd "$hop"; awk '$2 ~ /^\.\/(hop|regroup|convert\.py|groups\.tag|converted\/id_by_row\.npy)$/' artifacts.sha256 |
    sha256sum --strict --status -c -)
(cd "$parent"; awk '$2 ~ /^output_00003\//' "$out/parent.sha256" | sha256sum --strict --status -c -)
sha256sum "$hop"/{hop,regroup,convert.py,groups.tag,converted/id_by_row.npy} >hop_inputs.sha256
printf '%s\n' 'Read-only parent halo analysis. Zero RAMSES outputs or backups.' >policy.txt
py g451_parent_assembly.py reference "$parent/output_00003/data_00003.h5" \
    "$hop/groups.tag" "$hop/converted/id_by_row.npy" "$out"

epoch(){
    local label=$1 number=$2
    local work=$scratch/$label
    local relative=output_$number/data_$number.h5
    mkdir "$work"
    py "$hop/convert.py" "$parent/$relative" "$work/converted" >"$out/$label.convert.log"
    local expected actual
    expected=$(awk -v file="$relative" '$2==file {print $1}' "$out/parent.sha256")
    actual=$(py -c 'import json,sys; print(json.load(open(sys.argv[1]))["input_sha256"])' "$work/converted/conversion.json")
    [[ $expected =~ ^[a-f0-9]{64}$ && $actual == "$expected" ]]
    (cd "$work"
     "$hop/hop" -in converted/simple.dat -p 1.0 -o density >"$out/$label.hop.log" 2>&1
     "$hop/regroup" -root density -douter 80.0 -dsaddle 200.0 -dpeak 240.0 -f77 -o groups \
        >"$out/$label.regroup.log" 2>&1
     sha256sum groups.tag converted/id_by_row.npy >"$out/$label.tags.sha256")
    py "$out/g451_parent_assembly.py" "$label" "$parent/$relative" "$work/groups.tag" \
        "$work/converted/id_by_row.npy" "$out"
}
epoch z4 00001 &
pid4=$!
epoch z1 00002 &
pid1=$!
status=0
wait "$pid4" || status=$?
wait "$pid1" || status=$?
(( status == 0 ))
sha256sum job.sbatch revision.txt policy.txt *.py *.json *.csv *.npz *.log \
    parent.sha256 hop_inputs.sha256 z{1,4}.tags.sha256 >artifacts.sha256
echo G451_PARENT_ASSEMBLY_VERIFIED >COMPLETE
