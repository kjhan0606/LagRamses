#!/bin/bash
#SBATCH --job-name=rar-g451-shear
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_shear_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_shear_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $# -ge 2 ]]
mode=$2
if [[ $mode == z39 ]]; then
    # Explicitly bind the verified pair, QUMOND writer and LCDM writer,
    # in the order used by the paired kinematic analysis.
    [[ $# == 5 ]]
    for job in "$3" "$4" "$5"; do [[ $job =~ ^[1-9][0-9]*$ ]]; done
    [[ $3 != "$4" && $3 != "$5" && $4 != "$5" ]]
    [[ $5 != 1804895 && $4 != 1907888 ]]
else
    [[ $# == 2 ]]
fi
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_shear.sbatch)
out=$base/analysis/g451_shear_$SLURM_JOB_ID
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$mode" >mode.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_shear g451_tracer_flow lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
for pair in g451_tracer_flow_1891897/rates.json zoom_tag_spin_1804538/moments.json; do
    f=${pair##*/}
    show "results/$pair" >"$f"
    show "results/${pair%/*}/artifacts.sha256" |grep -F "  $f" |sha256sum --strict --status -c -
done
stage=$base/initial_conditions/g451_reader_inputs_1801722
case "$mode" in
    history)
        show results/g451_tracer_flow_1891897/snapshots.txt >snapshots.txt
        show results/g451_tracer_flow_1891897/artifacts.sha256 |grep -F '  snapshots.txt' |sha256sum --strict --status -c -
        (cd "$stage"; sha256sum --strict --status -c artifacts.sha256)
        grep -E '  [lq]/ic12/ic_(refmap|deltab|velb[xyz])$' "$stage/views.sha256" >selected.sha256
        test "$(wc -l <selected.sha256)" == 10
        (cd "$stage"; sha256sum --strict --status -c "$out/selected.sha256")
        sha256sum "$stage"/{views,artifacts}.sha256 >parents.sha256 ;;
    step621|z39)
        if [[ $mode == step621 ]];then
            id=1890162; l=1804836; q=1804835; num=00004
        else
            id=$3; q=$4; l=$5; num=00005
        fi
        pair=$base/analysis/g451_pair_update_$id
        (cd "$pair"; grep -Fxq "G451_PAIR_VERIFIED $mode" COMPLETE
         test ! -e FAILED
         grep -Fq '  snapshots.txt' artifacts.sha256
         sha256sum --strict --status -c artifacts.sha256 sources.sha256)
        echo "$mode $base/runs/g451_${mode}_l_$l/output_$num/data_$num.h5 $base/runs/g451_${mode}_q_$q/output_$num/data_$num.h5" >snapshots.txt
        cmp snapshots.txt "$pair/snapshots.txt"
        if [[ $mode == z39 ]]; then
            grep -Fxq 'G451_Z39_VERIFIED l' "$base/runs/g451_z39_l_$l/COMPLETE"
            grep -Fxq 'G451_Z39_VERIFIED q' "$base/runs/g451_z39_q_$q/COMPLETE"
        fi
        sha256sum "$pair"/{artifacts,sources}.sha256 >parents.sha256 ;;
    control)
        n=$base/runs/g451_fixed_n_1891724
        grep -Fxq G451_FIXED_GAS_VERIFIED "$n/COMPLETE"
        echo "epoch $n/output_00001/data_00001.h5 $base/runs/g451_epoch_q_1801899/output_00001/data_00001.h5" >snapshots.txt
        sha256sum "$n"/{artifacts,inputs}.sha256 >parents.sha256 ;;
    *) exit 2 ;;
esac
while read -r name l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only ]]; then continue; fi
        [[ $p == "$base"/runs/g451_*/output_*/data_*.h5 && -f $p && ! -L $p ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"; test -s COMPLETE; test ! -e FAILED
         grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
         grep -Fq '  summary.json' artifacts.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{artifacts.sha256,checkpoint.sha256,summary.json} >>parents.sha256
    done
done <snapshots.txt
sha256sum *.py rates.json moments.json parents.sha256 snapshots.txt mode.txt revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_shear.py "$stage" "$mode"
sha256sum --status --strict -c inputs.sha256 parents.sha256
extras=()
if [[ $mode == history ]];then extras=(selected.sha256);fi
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 parents.sha256 snapshots.txt "${extras[@]}" fits.json fits.csv >artifacts.sha256
echo "G451_SHEAR_VERIFIED_$mode" >COMPLETE
