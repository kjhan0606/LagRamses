#!/bin/bash
#SBATCH --job-name=rar-g451-circ
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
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
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_circulation rar_zoom_ring_forces rar_zoom_gas_rotation ngc2403_radial_contrast \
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
case $mode in
    replay) pair 1872055 extend 1804770 1804769 00003
            pair 1880119 step621 none 1804835 00004 ;;
    step621) pair 1890162 step621 1804836 1804835 00004 ;;
    z39) [[ ( $# == 3 || ( $# == 4 && $4 =~ ^[1-9][0-9]*$ ) ) && $3 =~ ^[1-9][0-9]*$ ]]
         pair "$3" z39 1804895 "${4:-1907888}" 00005 ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch revision.txt *.py */*.json */snapshots.txt pairs.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_circulation.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt pairs.txt inputs.sha256 parents.sha256 rings.csv summary.json >artifacts.sha256
echo "G451_CIRCULATION_VERIFIED_$mode" >COMPLETE
