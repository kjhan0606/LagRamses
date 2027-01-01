#!/bin/bash
#SBATCH --job-name=rar-g451-circ
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_circulation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_circulation_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_circulation.sbatch)
out=$base/analysis/g451_circulation_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' 'Read-only G451 gas circulation. Zero snapshots or backups.' >policy.txt
for f in g451_circulation test_g451_circulation g451_rotation_extent rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast \
         ramses_snapshot_units lcdm_g205_spatial_refinement_z49 zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
pair(){
    local id=$1 stage=$2 l=$3 q=$4 num=$5 parent=$base/analysis/g451_pair_update_$1
    local lp=$base/runs/g451_${stage}_l_$l qp=$base/runs/g451_${stage}_q_$q
    local left=$lp/output_$num/data_$num.h5 right=$qp/output_$num/data_$num.h5
    local marker=G451_PAIR_VERIFIED
    if [[ $l == none ]]; then left=q_only; marker=G451_SINGLE_Q_VERIFIED; fi
    grep -Fxq "$marker $stage" "$parent/COMPLETE"
    grep -Fxq "$stage $left $right" "$parent/snapshots.txt"
    (cd "$parent"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
    sha256sum "$parent"/{COMPLETE,artifacts.sha256,sources.sha256} >>parents.sha256
    mkdir "$id"
    cp "$parent"/{report.json,measurements.json,snapshots.txt} "$id/"
    (cd "$id"; for f in report.json measurements.json snapshots.txt; do
        grep -F "  $f" "$parent/artifacts.sha256" |sha256sum --strict --status -c -
    done)
    for path in "$left" "$right"; do
        if [[ $path == q_only ]]; then continue; fi
        dir=$(dirname "$(dirname "$path")")
        [[ -f $path && ! -L $path && ! -e $dir/FAILED ]]
        grep -Fq "  ${path#"$dir"/}" "$dir/checkpoint.sha256"
        (cd "$dir"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256} >>parents.sha256
    done
    echo "$id $stage $left $right" >>pairs.txt
}
py=/home/kjhan/miniconda3/bin/python
verify_writer(){
    local model=$1 job=$2
    local dir=$base/runs/${prefix}_${model}_$job
    local file=output_$num/data_$num.h5
    cd "$dir"
    [[ ! -e FAILED && -f $file && ! -L $file ]]
    grep -Fxq "$marker $model" COMPLETE
    grep -Fxq "$(sha256sum "$dir/checkpoint.sha256")" "$parent/$manifest"
    grep -Fxq "$(sha256sum "$dir/artifacts.sha256")" "$parent/$manifest"
    grep -Fq "  $file" checkpoint.sha256
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    if [[ $mode == z39 ]]; then
        grep -Fxq "$(sha256sum policy.json)" artifacts.sha256
        grep -Fxq "$(sha256sum effective.nml)" inputs.sha256
        cd "$out"
        "$py" -sB -c 'from g451_circulation import check_transport
from pathlib import Path
import sys
check_transport(Path(sys.argv[1]))' "$dir"
    fi
}
registered_pair(){
    local id=$1 rev_parent=$2 l=$3 q=$4
    [[ $id =~ ^[1-9][0-9]*$ && $rev_parent =~ ^[0-9a-f]{40}$ ]]
    [[ $l =~ ^[1-9][0-9]*$ && $q =~ ^[1-9][0-9]*$ && $l != "$q" ]]
    local parent marker prefix manifest num left right
    if [[ $mode == first ]]; then
        parent=$base/analysis/g451_l13_report_first_$id
        prefix=g451_l13_epoch marker=G451_L13_EPOCH_VERIFIED num=00001 manifest=parents.sha256
        grep -Fxq 'G451_L13_REPORT_VERIFIED first' "$parent/COMPLETE"
    else
        parent=$base/analysis/g451_pair_update_$id
        prefix=g451_z39 marker=G451_Z39_VERIFIED num=00005 manifest=sources.sha256
        grep -Fxq 'G451_PAIR_VERIFIED z39' "$parent/COMPLETE"
    fi
    left=$base/runs/${prefix}_l_$l/output_$num/data_$num.h5
    right=$base/runs/${prefix}_q_$q/output_$num/data_$num.h5
    [[ ! -e $parent/FAILED && $(cat "$parent/revision.txt") == "$rev_parent" ]]
    if [[ $mode == first ]]; then
        cmp "$parent/snapshots.txt" <(printf '%s\n' "$left" "$right")
    else
        cmp "$parent/snapshots.txt" <(printf 'z39 %s %s\n' "$left" "$right")
    fi
    (cd "$parent"; sha256sum --strict --status -c artifacts.sha256 "$manifest")
    sha256sum "$parent"/{artifacts.sha256,COMPLETE,revision.txt,snapshots.txt,"$manifest"} >parents.sha256
    mkdir "$id"
    local inputs=(report.json snapshots.txt)
    if [[ $mode == z39 ]]; then inputs+=(measurements.json); fi
    for file in "${inputs[@]}"; do
        cp "$parent/$file" "$id/"
        (cd "$id"; grep -Fxq "$(sha256sum "$file")" "$parent/artifacts.sha256")
    done
    verify_writer l "$l" &
    local lp=$!
    verify_writer q "$q" &
    local qp=$!
    local status=0
    wait "$lp" || status=1
    wait "$qp" || status=1
    [[ $status == 0 ]]
    printf '%s %s %s %s\n' "$id" "$mode" "$left" "$right" >pairs.txt
}
case $mode in
    replay) pair 1872055 extend 1804770 1804769 00003
            pair 1880119 step621 none 1804835 00004 ;;
    step621) pair 1890162 step621 1804836 1804835 00004 ;;
    z39|first) [[ $# == 6 && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
               registered_pair "$3" "$4" "$5" "$6" ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch revision.txt policy.txt *.py */*.json */snapshots.txt pairs.txt >inputs.sha256
"$py" -sB -m unittest -v test_g451_circulation >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
"$py" -sB g451_circulation.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt pairs.txt inputs.sha256 parents.sha256 tests.log rings.csv summary.json >artifacts.sha256
echo "G451_CIRCULATION_VERIFIED_$mode" >COMPLETE
