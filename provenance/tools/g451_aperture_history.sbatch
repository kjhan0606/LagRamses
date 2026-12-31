#!/bin/bash
#SBATCH --job-name=rar-g451-apertures
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=5G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_aperture_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_aperture_history_%j.err
# Read saved ICs and AMR leaves. No time evolution or new simulation outputs.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
seed=$base/initial_conditions/g451_seed_pair_1801685
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == early || $mode == step621 || $mode == z39 ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_aperture_history.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_aperture_history_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
echo "$mode" >mode.txt
cp "$0" job.sbatch
for name in g451_aperture_history test_g451_aperture_history lcdm_g205_spatial_refinement_z49 \
            lcdm_g434_trace_density ramses_snapshot_units zoom_paired_ages; do
    show "tools/$name.py" >"$name.py"
done
stage_file(){
    local source=$1 file=$2 list=${3:-artifacts.sha256}
    show "results/$source/$file" >"$file"
    show "results/$source/$list" |grep -F "  $file" |sha256sum --strict --status -c -
}
stage_file g451_region_history_1860287 parent_cells.csv.gz
stage_file g451_resolution_1898796 resolution.json grammar.sha256
extra=()
if [[ $mode == early ]]; then
    [[ $# == 2 ]]
    stage_file g451_trace_ic_models_1802002 fields.sha256
    stage_file g451_sf_coverage_1884299 snapshots.txt
    stage_file g451_sf_coverage_1884299 sources.sha256
    sha256sum --strict --status -c sources.sha256
    grep -E '  [lq]/ics/level_012/ic_(deltab|refmap|velb[xyz])$' fields.sha256 >selected.sha256
    test "$(wc -l <selected.sha256)" = 10
    (cd "$seed";sha256sum --strict --status -c "$out/selected.sha256")
    sha256sum "$seed"/{COMPLETE,artifacts.sha256,fields.sha256} >parents.sha256
    extra=(fields.sha256 selected.sha256 sources.sha256)
else
    [[ $3 =~ ^[1-9][0-9]*$ ]]
    if [[ $mode == step621 ]]; then
        [[ $# == 3 ]]
        prior=early; id=1898803; previous_rev=$rev
    else
        [[ $# == 4 && $3 == 1898905 && $4 =~ ^[1-9][0-9]*$ ]]
        prior=step621; id=$4
        previous_rev=acc8478f69b4862ac92e26055c349ff255b2d7f9
    fi
    prev=$base/analysis/g451_aperture_history_$3
    check=$base/analysis/g451_resolution_$id
    grep -Fxq "G451_APERTURES_VERIFIED $prior" "$prev/COMPLETE"
    grep -Fxq "$previous_rev" "$prev/revision.txt"
    if [[ $mode == z39 ]]; then
        grep -Fxq "$rev" "$check/revision.txt"
        # Only the Slurm job bindings changed. Match all analysis sources and selections.
        (cd "$prev"; sha256sum --strict --status -c inputs.sha256)
        for f in *.py parent_cells.csv.gz resolution.json; do cmp "$f" "$prev/$f"; done
    fi
    grep -Fxq "G451_RESOLUTION_VERIFIED $mode" "$check/COMPLETE"
    for dir in "$prev" "$check";do
        (cd "$dir";sha256sum --strict --status -c artifacts.sha256)
    done
    sha256sum "$prev"/{COMPLETE,artifacts.sha256,history.json,series.npz} \
        "$check"/{COMPLETE,artifacts.sha256,snapshots.txt,snapshots.sha256} >parents.sha256
    cp "$prev/history.json" previous.json
    cp "$prev/series.npz" previous.npz
    cp "$check/snapshots.txt" .
    extra=(previous.json previous.npz)
fi
sha256sum *.py job.sbatch mode.txt revision.txt resolution.json parent_cells.csv.gz snapshots.txt \
    "${extra[@]}" >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
"$python" -sB test_g451_aperture_history.py >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
while read -r stage l q;do
    for path in "$l" "$q";do
        if [[ $path == q_only ]];then continue; fi
        [[ $path == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f $path && ! -L $path ]]
        dir=$(dirname "$(dirname "$path")")
        rel=${path#"$dir"/}
        if [[ $mode != early ]];then
            grep -Fxq "$(grep -F "  $rel" "$dir/checkpoint.sha256"|sed "s|  output_|  $dir/output_|")" "$check/snapshots.sha256"
            # The fourth QUMOND output is already included in the early history.
            if [[ $stage == step621 && $path == "$q" ]];then
                grep -Fq "  $dir/checkpoint.sha256" "$prev/parents.sha256"
                grep -Fxq "$(sha256sum "$dir/checkpoint.sha256")" "$prev/parents.sha256"
                continue
            fi
        fi
        (cd "$dir"
         test -s COMPLETE && test ! -e FAILED || exit 1
         grep -Fq "  $rel" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{COMPLETE,artifacts.sha256,summary.json,checkpoint.sha256} >>parents.sha256
    done
done <snapshots.txt
"$python" -sB g451_aperture_history.py "$seed" "$mode"
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt mode.txt parent_cells.csv.gz inputs.sha256 parents.sha256 \
    snapshots.txt tests.log centres.csv history.json series.npz >artifacts.sha256
echo "G451_APERTURES_VERIFIED $mode" >COMPLETE
